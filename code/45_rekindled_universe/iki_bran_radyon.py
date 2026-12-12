# -*- coding: utf-8 -*-
"""Makale 45 / Paper 45 — İki branlı radyon ısınması / two-brane radion reheating.

(1) Statik: kararlı RS1'de radyonun UV ve IR brana bağlaşım oranı w^2 (Collins, Holman,
    Martin 2003, Denk. 1), bozunma hızı oranı Gamma_UV/Gamma_IR = w^4. Salınım genliği a
    için <(1+a cos)^4> = 1 + 3a^2 + 3a^4/8.
(2) Zamana bağlı: çarpışmadan sonra radyon w=1'den w0'a iner; aktarım sürtünmesi
    Gamma_IR = G0/w^2, Gamma_UV = G0 w^2; GW benzeri potansiyel; 4B Hubble sürtünmesi.
    Static and time-dependent estimates; both orientations.
Çıktı / output: iki_bran_radyon_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp

C = (8/7)*(11/4)**(4/3) + 3      # Delta N_eff = C x^4 (CMB: ayna foton + 3 ayna nötrino)
LIM = 0.107                      # Goldstein & Hill 2026, %95
out = []
p = out.append
p(f"C = {C:.3f}  (Delta N_eff = C x^4, CMB)\n")

F = lambda a: 1 + 3*a**2 + 3*a**4/8
p("STATIK / STATIC")
p(" w     | A: biz UV (ayna IR) dNeff | B: biz IR (ayna UV) a=0   a=0.3   a=0.5")
for w in (0.212, 0.25, 0.30, 0.33, 0.35, 0.40, 0.445):
    p(f" {w:.3f} | {C*w**-4:10.1f}               | {C*w**4:.4f}  {C*w**4*F(0.3):.4f}  {C*w**4*F(0.5):.4f}")
for a in (0, 0.3, 0.5):
    p(f" B, a={a}: w_max = {(LIM/C/F(a))**0.25:.3f}")

# Doğrudan çarpışma payı eps, ayna payı s_c (parametre) / direct collision share
from scipy.optimize import brentq
def dN(w, eps, sc):
    r = w**4/(1+w**4)
    m = eps*sc + (1-eps)*r; u = eps*(1-sc) + (1-eps)*(1-r)
    return C*m/u
p("\n B yönelimi, doğrudan payın üst sınırı eps_max / max direct share")
p(" w     | s_c=0.10  0.20  0.30")
for w in (0.212, 0.25, 0.30, 0.33):
    row=[]
    for sc in (0.10, 0.20, 0.30):
        g = lambda e: dN(w, e, sc) - LIM
        row.append(brentq(g, 0, 1) if g(0) < 0 else float('nan'))
    p(f" {w:.3f} | " + "  ".join(f"{x:.3f}" for x in row))

# Zamana bağlı / time dependent (M_Pl=1, A=1)
S6 = np.sqrt(6)
def run(w0, v, G0, eg=0.1, tmax=4e4):
    V = lambda w: w**4*((w/w0)**eg-1)**2
    def dVdw(w):
        x=(w/w0)**eg; return 4*w**3*(x-1)**2 + w**4*2*(x-1)*eg*x/w
    def rhs(t, y):
        phi, pi, rU, rI = y; w = max(phi/S6, 1e-6)
        GI, GU = G0/w**2, G0*w**2
        H = np.sqrt(max(0.5*pi**2+V(w)+rU+rI, 0)/3)
        return [pi, -3*H*pi - dVdw(w)/S6 - (GI+GU)*pi, -4*H*rU+GU*pi**2, -4*H*rI+GI*pi**2]
    low = lambda t, y: y[0]/S6 - 0.02
    low.terminal = True
    s = solve_ivp(rhs, (0, tmax), [S6*0.999, -v, 0, 0], method='LSODA', rtol=1e-8, atol=1e-14, events=low)
    phi, pi, rU, rI = s.y[:, -1]; w = phi/S6
    rphi = 0.5*pi**2 + V(w)
    fU = w0**4/(1+w0**4)
    U = rU + rphi*fU; I = rI + rphi*(1-fU)
    ok = (s.status != 1) and abs(w-w0)/w0 < 0.5
    return ok, U, I

p("\nZAMANA BAGLI / TIME DEPENDENT: dNeff[B yönelimi], G0 taraması (x = tutulamadı)")
G = np.logspace(-3, 1, 17)
p(" G0: " + " ".join(f"{g:6.3g}" for g in G))
for w0 in (0.21, 0.25, 0.30, 0.35):
    for v in (0.05, 0.5):
        row=[]; okc=0; Amin=1e9
        for G0 in G:
            ok, U, I = run(w0, v, G0)
            if not ok: row.append("     x"); continue
            d = C*U/I; row.append(f"{d:6.3f}"); okc += d < LIM; Amin = min(Amin, C*I/U)
        p(f" w0={w0:.2f} v={v}: geçen {okc}/17 | " + " ".join(row))
        p(f"      A yönelimi (biz UV) en küçük dNeff = {Amin:.3g}")
p(f" statik w0^4 tahmini: " + ", ".join(f"{w}:{C*w**4:.3f}" for w in (0.21, 0.25, 0.30, 0.35)))

open("iki_bran_radyon_cikti.txt", "w").write("\n".join(out) + "\n")
print("\n".join(out))
