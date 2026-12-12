# -*- coding: utf-8 -*-
"""Makale 47 / Paper 47 — H45 aynasinin isiksiz kara delik buyumesi icin Soltan sinamasi.

Model (Makale 44 v2 defteri): ayna, bir kara delige kendi Eddington hizinin s kesriyle toplanirsa
bizim Eddington buyume hizimiza f = s/w^3 ekler (isik uretmeden). Nufus ortalamasinda:
    d rho_BH/dt = BHAD_isik(t) + <f>(t) rho_BH(t) / t_E ,   t_E = 0.45 Gyr * eps/(1-eps)
BHAD_isik: Madau-Dickinson (2014) yildiz olusum bicimi, toplami Ueda vd. (2014) rho_XLF = 3.9e5 (0.1/eps)
olacak bicimde olceklenir (BHAD/SFRD sabit varsayimi).
Ayna katkisi <f> = f0 (z > z_kapan), 0 (z < z_kapan).  Karanlik kesir F = rho_karanlik(0)/rho_BH(0).
Senaryolar (yerel rho_BH):  klasik 4.8e5 +- 0.7e5 (Vika vd./Li vd.) ; Liepold & Ma (2024) 1.8e6.
Cikti: soltan47_cikti.txt
"""
import numpy as np
from scipy.integrate import quad, solve_ivp

out = []; p_ = out.append
H0, Om = 67.7, 0.31
Hz = lambda z: H0*np.sqrt(Om*(1+z)**3 + 1 - Om)
GYR = 977.8  # 1/H0 [Gyr] = 977.8/H0
t_of_z = lambda z: quad(lambda x: GYR/((1+x)*Hz(x)), z, np.inf)[0]
psi = lambda z: (1+z)**2.7/(1 + ((1+z)/2.9)**5.6)        # MD14 bicimi

zg = np.concatenate([np.linspace(0, 6, 241), np.linspace(6.05, 30, 200)])
tg = np.array([t_of_z(z) for z in zg])
# dt/dz
dtdz = lambda z: GYR/((1+z)*Hz(z))
norm = quad(lambda z: psi(z)*dtdz(z), 0, 30)[0]

def run(eps, f0, z_off, rho_lum_tot):
    tE = 0.45*eps/(1-eps)
    A = rho_lum_tot/norm
    # z = 30'dan 0'a, z ile entegre: d rho/dz = -(dt/dz)[A psi + f rho/tE]
    def rhs(z, y):
        rl, rt = y
        f = f0 if z > z_off else 0.0
        return [-dtdz(z)*A*psi(z), -dtdz(z)*(A*psi(z) + f*rt/tE)]
    s = solve_ivp(rhs, [30, 0], [0.0, 0.0], rtol=1e-9, atol=1e-6, max_step=0.05, dense_output=True)
    rl, rt = s.y[:, -1]
    return rt, (rt - rl)/rt, s

p_("Isik butcesi (Ueda vd. 2014): rho_XLF = 3.9e5 (0.1/eps) [Msun/Mpc^3]  (eps = 0.1 icin yerel klasik ile uyumlu)")
cases = [("klasik, 1-sigma ust (5.5e5)", 5.5e5), ("klasik, 2-sigma ust (6.2e5)", 6.2e5), ("Liepold & Ma 2024 (1.8e6)", 1.8e6)]
eps = 0.1
rlum = 3.9e5*(0.1/eps)*(1-eps)/0.9
p_(f"  eps = {eps}: isiktan toplanan {rlum:.2e}")
for lab, r0 in cases:
    p_(f"  {lab}: izin verilen karanlik kesir F_max = {max(0, 1 - rlum/r0):.2f}")

# (1) surekli (hic kapanmayan) ayna: f0 ust siniri
p_("\n(1) Surekli ayna toplanmasi (z_kapan = 0): <f> ust siniri")
def fmax(Fmax, z_off, eps=0.1):
    rl = 3.9e5*(0.1/eps)*(1-eps)/0.9
    lo, hi = 0.0, 50.0
    for _ in range(60):
        m = 0.5*(lo+hi)
        F = run(eps, m, z_off, rl)[1]
        lo, hi = (m, hi) if F < Fmax else (lo, m)
    return lo
w_lo, w_hi = 0.21, 0.347
for lab, r0 in cases:
    Fm = max(0, 1 - rlum/r0)
    fm = fmax(Fm, 0.0)
    p_(f"  {lab}: <f> < {fm:.4f}  =>  s < {fm*w_lo**3:.1e} (w=0.21) .. {fm*w_hi**3:.1e} (w=0.347)")

# (2) erken kapanan ayna: f0 = 1 (UHZ1/QSO1 duzeyi) icin en gec kapanma kirmizi kaymasi
p_("\n(2) Erken kapanan ayna: verilen <f0> icin izinli en gec kapanma z_kapan")
for lab, r0 in cases:
    Fm = max(0, 1 - rlum/r0)
    row = []
    for f0 in (0.01, 0.1, 1.0):
        lo, hi = 0.0, 29.0
        if run(eps, f0, 29.0, rlum)[1] > Fm:
            row.append(f"f0={f0}: hic"); continue
        for _ in range(40):
            m = 0.5*(lo+hi)
            F = run(eps, f0, m, rlum)[1]
            lo, hi = (lo, m) if F < Fm else (m, hi)
        row.append(f"f0={f0}: z_kapan >= {hi:.2f}")
    p_(f"  {lab}: " + ";  ".join(row))

# (3) Liepold & Ma fazlasini aynanin karsilamasi
p_("\n(3) Liepold & Ma fazlasini (F = 0.78) ayna karsilarsa gereken <f>")
for z_off in (0.0, 1.0, 2.0, 3.0):
    fm = fmax(1 - rlum/1.8e6, z_off)
    p_(f"  ayna z > {z_off} boyunca etkin: <f> = {fm:.4f}  => nufus ortalamasi s = {fm*w_lo**3:.1e} .. {fm*w_hi**3:.1e}")

# (4) verim yozlasmasi: eps 0.057-0.32 araliginda isiktan toplanan
p_("\n(4) Verim yozlasmasi: isiktan toplanan kutle eps'e bagli")
for e in (0.057, 0.1, 0.2, 0.32):
    rl = 3.9e5*(0.1/e)*(1-e)/0.9
    p_(f"  eps={e}: rho_isik = {rl:.2e};  klasik 4.8e5'e gore F = {1-rl/4.8e5:+.2f};  Liepold&Ma'ya gore F = {1-rl/1.8e6:+.2f}")

# (5) z=6 butcesi: ayna kapanmadan once ne kadar kutle uretir
p_("\n(5) Erken evre: f0 = 1, z_kapan = 6 icin z = 6'da karanlik kesir")
rt, F, s = run(eps, 1.0, 6.0, rlum)
y6 = s.sol(6.0); p_(f"  rho_BH(z=6) = {y6[1]:.2e}, isik = {y6[0]:.2e}, karanlik kesir(z=6) = {(y6[1]-y6[0])/y6[1]:.3f};  bugun F = {F:.4f}")
for f0 in (0.3, 1.0, 3.0):
    rt, F, s = run(eps, f0, 6.0, rlum); y6 = s.sol(6.0)
    p_(f"  f0 = {f0}: z = 6'da rho_karanlik/rho_isik = {(y6[1]-y6[0])/y6[0]:.2f}; bugun F = {F:.4f}")

# Sekil verisi: <f0> izgarasinda en gec kapanma z
def zoff(f0, Fm, eps=0.1):
    if run(eps, f0, 29.0, rlum)[1] > Fm: return np.nan
    lo, hi = 0.0, 29.0
    for _ in range(30):
        m = 0.5*(lo+hi); F = run(eps, f0, m, rlum)[1]
        lo, hi = (lo, m) if F < Fm else (m, hi)
    return hi
fg = np.logspace(-2.5, 0.5, 13)
zz = {lab: np.array([zoff(f, max(0, 1 - rlum/r0)) for f in fg]) for lab, r0 in cases[:1] + cases[2:]}
np.savez("soltan47_veri.npz", f0=fg, z_klasik=zz[cases[0][0]], z_lm=zz[cases[2][0]])
open("soltan47_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
