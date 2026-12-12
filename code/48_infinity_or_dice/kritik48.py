# -*- coding: utf-8 -*-
"""
kritik48.py — Hipotez 1: "kritik yarıçap duvarı".  Yarıçap modülü R, R_c = 1 kritik yarıçapında tekil olan iki döngü
düzeyindeki itici bir terimle tutulur:
        V(s, R) = −A s^{-2} R^{-4} + B s^{-3} (R − 1)^{-k}
Vadi: d ≡ R − 1,  d^{k+1} (1+d)^{-5} = kB/(4A s).  Zarf teoremi: n_etkin = −∂ ln V/∂ ln s|_R = 2 − r/(1−r),  r = 4d/(k(1+d)).
r, s ile yavaş değişir (d ∝ s^{-1/(k+1)}) → küçük NEGATİF kayma.  Sınama: (1) eğim ve kayma, k'ye göre; Planck 2018 kayma
profiliyle karşılaştırma;  (2) iki alanlı dinamik denetim;  (3) vadinin sertliği.
"""
import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
b = 2*np.sqrt(2.0)
def ns_of_n(n):
    c = n*np.sqrt(2.0); return 1 + 2*c*(c - b)/(c*c - 2)
def dmax(k): return (k + 1)/(4 - k) if k < 4 else 50.0          # g(d) = d^{k+1}(1+d)^{-5} en büyük olduğu yer (k < 4)
def lns_min(k):                                                   # vadinin var olduğu en küçük ln s (biraz payla)
    dm = dmax(k); return np.log(k/4) - ((k + 1)*np.log(dm) - 5*np.log1p(dm)) + 0.05
def d_of(lns, k):                       # A = B = 1; küçük kök (en küçük değer)
    lr = np.log(k/4) - lns
    x = brentq(lambda ld: (k + 1)*ld - 5*np.log1p(np.exp(ld)) - lr, -800.0, np.log(dmax(k)))
    return np.exp(x)
def n_of(lns, k):
    d = d_of(lns, k); r = 4*d/(k*(1 + d)); return 2 - r/(1 - r), d, r
def ns_s(lns, k): return ns_of_n(n_of(lns, k)[0])
def ls_pivot(k, ns=0.9682):
    n = brentq(lambda x: ns_of_n(x) - ns, 1.5, 2.0); r = (2 - n)/(3 - n)          # 2 − r/(1−r) = n
    d = r*k/(4 - r*k)
    return np.log(k/4) - ((k + 1)*np.log(d) - 5*np.log1p(d))

prof = json.load(open("./planck48_sonuc.json"))
al_g = np.array([x[0] for x in prof["profiles"]["RUN"]]); ch_g = np.array([x[1] for x in prof["profiles"]["RUN"]])
chPL = prof["summary"]["PL"][3]
def dchi(al): return float(np.interp(al, al_g, ch_g)) - chPL

p_("(1) Pivotta n_s = 0,9682 olacak biçimde vadi; kayma α_s = dn_s/d ln k (d ln s/d ln k = −2n/(n²−1))")
p_("     k     d = R/R_c − 1    r = iki döngü/tek döngü    n_etkin     α_s        β_s (kaymanın kayması)   κ·m_R/|H|    Planck Δχ² (güç yasasına göre)")
rows = {}
for k in [1, 2, 3, 4, 6, 10, 20, 50]:
    ls = ls_pivot(k)
    n, d, r = n_of(ls, k)
    slope = -2*n/(n*n - 1)                                    # d ln s / d ln k
    h = 0.05
    f = lambda L: ns_s(ls + slope*L, k)                       # n_s(ln k)
    a_s = (f(h) - f(-h))/(2*h); b_s = (f(h) - 2*f(0) + f(-h))/h**2
    eps = n*n; mR = np.sqrt((-20 + 4*(k + 1)*(1 + d)/d)*(eps - 3)/(1 - r))
    rows[k] = (d, r, n, a_s)
    p_(f"    {k:3d}     {d:8.4f}           {r:7.4f}              {n:.5f}   {a_s:+.5f}     {b_s:+.1e}               {mR:6.1f}        {dchi(a_s):+6.2f}")
p_(f"    çözümsel: α_s ≈ −(4/3)·(2n/(n²−1))·r/(k+1) = −{4/3*2*1.9766/(1.9766**2-1)*0.0229:.4f}/(k+1)")
p_(f"    Planck 2018 (kendi uyumumuz): α_s = {prof['summary']['RUN'][0]:+.4f} ({prof['summary']['RUN'][1]:+.4f} … {prof['summary']['RUN'][2]:+.4f}); en iyi kaymalı model Δχ² = {prof['summary']['RUN'][3]-chPL:+.2f}")
p_("    karşılaştırma: kuvvet yasası duvarı (egim48): α_s = 0, gereken üs q ≈ 175.")

p_("\n(2) İki alanlı dinamik denetim (φ = ln s/√2, ρ = ln R, κ = 1): vadiden başlat; yerel ε ile zarf öngörüsü n_etkin²")
def run2(k, lns0, dn=2.0):
    s2 = np.sqrt(2.0)
    def parts(ph, rh):
        R = np.exp(rh); v1 = -np.exp(-2*s2*ph)*R**-4; v2 = np.exp(-3*s2*ph)*(R - 1)**-k
        Vt = v1 + v2
        return Vt, (2*s2*v1 + 3*s2*v2)/Vt, (4*v1 + k*R/(R - 1)*v2)/Vt
    def rhs(nn, y):
        X1, X2, ph, rh = y
        Vt, c1, c2 = parts(ph, rh)
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
        return [-X1*(eps - 3) + np.sqrt(1.5)*c1*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c2*Y2, -np.sqrt(6)*X1, -np.sqrt(6)*X2]
    n0, d0, r0 = n_of(lns0, k)
    dl = (np.log(1 + d_of(lns0 + 1e-4, k)) - np.log(1 + d_of(lns0 - 1e-4, k)))/2e-4      # d ln R*/d ln s
    X1 = np.sqrt(2)*n0/np.sqrt(6); X2 = X1*dl*np.sqrt(2)
    sol = solve_ivp(rhs, [0, dn], [X1, X2, lns0/np.sqrt(2), np.log(1 + d0)], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    res = []
    for nn in [0.5, 1.0, 1.5, 2.0]:
        w = np.linspace(nn - 0.08, nn + 0.08, 200); Y = sol.sol(w)
        eps = 3*(Y[0]**2 + Y[1]**2).mean(); lns = np.sqrt(2)*Y[2].mean()
        nloc, dloc, rloc = n_of(lns, k)
        res.append((nn, lns, eps, nloc*nloc, np.exp(Y[3].mean()) - 1, dloc))
    return res
for k in [2, 6]:
    ls = ls_pivot(k)
    p_(f"   k = {k}: başlangıç ln s = {ls + 8:.2f} (pivottan 8 birim zayıf bağlaşım yönünde)")
    for nn, lns, eps, n2, dnum, dval in run2(k, ls + 8.0):
        p_(f"      n = {nn:.1f} e-kat: ln s = {lns:7.3f};  ölçülen ε = {eps:.5f};  zarf n_etkin² = {n2:.5f};  d (dinamik) = {dnum:.5f}, d (vadi) = {dval:.5f}")
p_("   => yörünge vadiyi izler; yerel ε zarf öngörüsüyle uyuşur ve s azaldıkça yavaşça düşer (kayma).")

p_("\n(3) Okuma: gözlenen eğim, yarıçap modülünün kritik yarıçapın yüzde kaç üstünde oturduğunu söyler")
for k in [2, 4, 6, 10]:
    d, r, n, a_s = rows[k]
    p_(f"   k = {k:2d}: R = {1 + d:.4f} R_c (%{100*d:.1f} üstünde);  iki döngü terimi tek döngünün %{100*r:.2f}'i;  öngörülen kayma α_s = {a_s:+.4f}")
open("./kritik48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
