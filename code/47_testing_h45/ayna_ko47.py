# -*- coding: utf-8 -*-
"""Makale 47 / Paper 47 — H45 aynasinin kompakt cisimleri bizim brandan nasil gorunur?

Kurallar (Makale 36 v2, 44 v2, 45): biz negatif gerilimli (IR) branda, ayna pozitif gerilimli (UV) branda,
radyon kararli. Ayni Lagrange kutleleriyle:
  G(ayna, yerel) / G(biz, yerel) = 1/w^2,  ayna enerjileri bize 1/w kat maviye kaymis gorunur (E_gorunen = E_yerel / w).
(1) Her yildiz-yapisi kutle olcegi M ~ (hbar c / G)^{3/2} / m^2 aynada yerel olarak w^3 kat kucuktur; bizim
    birimlerimizde gorunen kutle w^3 / w = w^2 kat. Esdeger karanlik fermiyon kutlesi m_p / w.
(2) Kompaktlik C = G M /(R c^2) ve gelgit deformasyonu Lambda = (2/3) k2 C^-5 boyutsuzdur: degismez.
    Sayisal sinama: ayni durum denklemiyle TOV + Love sayisi, G ve G/w^2 icin.
(3) Agir radyonla mikromercek ve kutlecekim dalgasi ayni 4B metrigi gorur: iki kutle olcumu esittir.
(4) LVK O4a karanlik kara delik sinirinin (f_DBH ~ 1e-5, M_min = 1 Msun) kaba olceklemesi ve
    Fukugita & Peebles (2004) kalinti kesriyle ayna maddesinin karanlik madde payina ust sinir.
Cikti: ayna_ko47_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp

out = []; p_ = out.append
WS = (0.21, 0.25, 0.30, 0.347)
MCH = 5.83/4          # Chandrasekhar, mu_e = 2 (He/C/O), Msun
MP = 0.938            # GeV
p_("(1) Gorunen kutle olcekleri (bizim birimlerimiz, Msun)")
p_("   w      G orani  M_Ch     NS 1.17  NS 1.35  NS maks 2.0-2.3   KD 5-40          m_esdeger [GeV]  f_ISCO(1.35+1.35) [Hz]")
fisco = lambda Mtot: 4397.0/Mtot      # c^3/(6^{3/2} pi G M), Msun
for w in (1.0,) + WS:
    s = w*w
    p_(f"   {w:<6} {1/w**2:6.1f}  {MCH*s:6.3f}   {1.17*s:6.3f}   {1.35*s:6.3f}   {2.0*s:5.3f}-{2.3*s:5.3f}      {5*s:5.2f}-{40*s:5.2f}      {MP/w:6.2f}           {fisco(2.7*s):8.0f}")
p_("   (w = 1: bizim sektor.)  Siradan soguk notron yildizinin en kucuk kutlesi ~0.09 Msun (Haensel vd. 2002);")
p_("   cekirdek cokusuyle olusan bir proto-notron yildizi icin kararlilik siniri ~0.85 Msun (Lattimer & Prakash 2007).")

# (2) TOV + Love sayisi: politrop P = K rho^Gamma, eps = rho + P/(Gamma-1); c = 1, G serbest.
def tov_love(rhoc, G, K=100.0, Gam=2.0):
    P = lambda r: K*r**Gam
    def rho_of_P(Pv): return (max(Pv, 0)/K)**(1/Gam)
    def eps_of_P(Pv):
        r = rho_of_P(Pv); return r + Pv/(Gam - 1)
    def deps_dP(Pv):
        r = rho_of_P(Pv); drdP = 1/(K*Gam*r**(Gam-1)); return drdP + 1/(Gam - 1)
    def rhs(r, y):
        m, Pv, yy = y
        if Pv <= 0: return [0, 0, 0]
        e = eps_of_P(Pv)
        dm = 4*np.pi*r*r*e
        dP = -G*(e + Pv)*(m + 4*np.pi*r**3*Pv)/(r*(r - 2*G*m))
        F = (1 - 4*np.pi*G*r*r*(e - Pv))/(1 - 2*G*m/r)
        Q = (4*np.pi*G*r*r*(5*e + 9*Pv + (e + Pv)*deps_dP(Pv)) - 6)/(1 - 2*G*m/r) \
            - 4*(G*(m + 4*np.pi*r**3*Pv)/(r - 2*G*m))**2
        dy = -(yy*yy + yy*F + Q)/r
        return [dm, dP, dy]
    Pc = P(rhoc); r0 = 1e-6/np.sqrt(G)
    ec = eps_of_P(Pc)
    y0 = [4/3*np.pi*r0**3*ec, Pc, 2.0]
    ev = lambda r, y: y[1] - 1e-12*Pc; ev.terminal = True
    s = solve_ivp(rhs, [r0, 1e3/np.sqrt(G)], y0, events=ev, rtol=1e-10, atol=1e-14, max_step=0.01/np.sqrt(G))
    R = s.t[-1]; M, _, yR = s.y[:, -1]
    C = G*M/R
    k2 = (8/5)*C**5*(1-2*C)**2*(2+2*C*(yR-1)-yR) / (
        2*C*(6-3*yR+3*C*(5*yR-8)) + 4*C**3*(13-11*yR+C*(3*yR-2)+2*C*C*(1+yR))
        + 3*(1-2*C)**2*(2-yR+2*C*(yR-1))*np.log(1-2*C))
    Lam = (2/3)*k2/C**5
    return M, R, C, Lam
p_("\n(2) TOV + Love sayisi (Gamma = 2 politropu, ayni durum denklemi), G = 1 ve G = 1/w^2")
for rhoc in (1.28e-3,):
    M1, R1, C1, L1 = tov_love(rhoc, 1.0)
    p_(f"   G = 1      : M = {M1:.5f}, R = {R1:.4f}, C = {C1:.5f}, Lambda = {L1:.2f}")
    for w in (0.21, 0.347):
        Mw, Rw, Cw, Lw = tov_love(rhoc, 1/w**2)
        p_(f"   G = 1/w^2 (w={w}): M/M1 = {Mw/M1:.5f} (w^3 = {w**3:.5f}), R/R1 = {Rw/R1:.5f} (w = {w}), C = {Cw:.5f}, Lambda = {Lw:.2f}")
p_("   => yerel kutle w^3, yaricap w kat; C ve Lambda ayni. Bizim birimlerimizde kutle ve yaricap ayrica 1/w: gorunen M w^2, R w^2.")

# (4) LVK sinirinin olceklenmesi
p_("\n(4) LVK O4a karanlik kara delik siniri (f_DBH ~ (0.9-1.2)e-5, M_min = 1 Msun) ve kaba olcekleme")
p_("    birlesme orani ~ f/<M>, duyarli hacim ~ chirp^{5/2}  =>  f_sinir(M) ~ f_sinir(1) * M^{-3/2}  (us 1-2 bandi)")
Om_NS, Om_BH, Om_b = 0.00005, 0.00007, 0.045          # Fukugita & Peebles 2004
eps_rem = (Om_NS + Om_BH)/Om_b
p_(f"    bizim sektorde NS+KD kalinti kesri (Fukugita & Peebles 2004): ({Om_NS}+{Om_BH})/{Om_b} = {eps_rem:.2e}")
for w in WS:
    Mmin = 1.17*w*w
    row = []
    for n in (1.0, 1.5, 2.0):
        for f1 in (0.9e-5, 1.2e-5):
            row.append(f1*Mmin**(-n))
    fl, fh = min(row), max(row)
    fm = 1.05e-5*Mmin**-1.5
    p_(f"    w={w:<6} M_min = {Mmin:.3f}: f_sinir ~ {fm:.1e} (bant {fl:.1e}-{fh:.1e})  =>  ayna maddesinin KM payi X < {fm/eps_rem:.2f} (bant {fl/eps_rem:.2f}-{fh/eps_rem:.2f})")
p_("    (LVK aramasi M_min < 0.02 Msun icin bilgi vermez; aramadaki bilesenlerden biri 0.2-1 Msun araliginda olmalidir.)")

open("ayna_ko47_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
