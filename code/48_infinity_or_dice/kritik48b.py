# -*- coding: utf-8 -*-
"""
kritik48b.py — Hipotez 1'in kip düzeyinde sınanması.  kritik48'deki zarf (yarı durağan) hesabı, eğim hızlı değiştiğinde
arka planın çekiciyi gecikmeyle izlediğini gösterdi; burada dilaton aksiyonunun kip denklemi doğrudan çözülür:
     χ_nn + (ε − 3 − b φ_n) χ_n + (k/(a|H|))² χ = 0,    n = −ln a,  b = 2√2,
arka plan: iki alan (φ = ln s/√2, ρ = ln R).  P(k) = k³|χ|²/2π²  →  n_s(k), α_s(k).
Duvarlar:  'kritik': B s^{-3}(R−1)^{-k_w};  'kuvvet': B s^{-3} R^{-q} (denetim: α_s = 0);  'yok': tek döngü (denetim: n_s = 1).
"""
import numpy as np, json
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
b = 2*np.sqrt(2.0); s2 = np.sqrt(2.0)
prof = json.load(open("./planck48_sonuc.json"))
al_g = np.array([x[0] for x in prof["profiles"]["RUN"]]); ch_g = np.array([x[1] for x in prof["profiles"]["RUN"]]); chPL = prof["summary"]["PL"][3]
def dchi(al): return float(np.interp(al, al_g, ch_g)) - chPL if al_g[0] <= al <= al_g[-1] else np.nan

def make(kind, par):
    def parts(ph, rh):
        R = np.exp(rh); v1 = -np.exp(-2*s2*ph)*R**-4
        if kind == "kritik": v2 = np.exp(-3*s2*ph)*(R - 1)**-par; g2 = par*R/(R - 1)
        elif kind == "kuvvet": v2 = np.exp(-3*s2*ph)*R**-par; g2 = par
        else: v2 = 0.0; g2 = 0.0
        Vt = v1 + v2
        return (2*s2*v1 + 3*s2*v2)/Vt, (4*v1 + g2*v2)/Vt
    def valley(lns):                      # ∂V/∂ρ = 0
        if kind == "kritik":
            lr = np.log(par/4) - lns
            dmax = (par + 1)/(4 - par) if par < 4 else 50.0
            x = brentq(lambda ld: (par + 1)*ld - 5*np.log1p(np.exp(ld)) - lr, -800.0, np.log(dmax)); return np.log1p(np.exp(x))
        if kind == "kuvvet": return (np.log(par/4) - lns)/(par - 4)
        return 0.0
    def rhs(nn, y):
        X1, X2, ph, rh, lnH = y
        c1, c2 = parts(ph, rh)
        if kind == "yok": c2 = 0.0
        eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
        return [-X1*(eps - 3) + np.sqrt(1.5)*c1*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c2*Y2, -np.sqrt(6)*X1, -np.sqrt(6)*X2, eps]
    return parts, valley, rhs

def spectrum(kind, par, lns0, Ntot=11.0, nk=50):
    parts, valley, rhs = make(kind, par)
    rh0 = valley(lns0); dl = (valley(lns0 + 1e-4) - valley(lns0 - 1e-4))/2e-4
    c1, c2 = parts(lns0/s2, rh0); X1 = c1/np.sqrt(6)
    y0 = [X1, 0.0 if kind == "yok" else X1*dl*s2, lns0/s2, rh0, 0.0]
    bg = solve_ivp(rhs, [0, Ntot], y0, rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    ng = np.linspace(0, Ntot, 20001); Y = bg.sol(ng); L = Y[4] - ng                      # ln(a|H|)
    eps_g = 3*(Y[0]**2 + Y[1]**2); phn_g = -np.sqrt(6)*Y[0]
    sp_fr = CubicSpline(ng, eps_g - 3 - b*phn_g); sp_L = CubicSpline(ng, L); sp_ph = CubicSpline(ng, Y[2]); sp_phn = CubicSpline(ng, phn_g)
    n_ex = np.linspace(3.0 + 1.5, Ntot - 2.6, nk); lnk = np.interp(n_ex, ng, L)
    lnP = []
    for lk in lnk:
        ni = np.interp(lk - np.log(50.0), L, ng); nf = np.interp(lk + np.log(2000.0), L, ng)
        def mrhs(nn, y):
            fr = sp_fr(nn); w2 = np.exp(2*(lk - sp_L(nn)))
            return [y[2], y[3], -fr*y[2] - w2*y[0], -fr*y[3] - w2*y[1]]
        phn = float(sp_phn(ni))
        ci = -1j*50.0 + 1 + b*phn/2
        sol = solve_ivp(mrhs, [ni, nf], [1.0, 0.0, ci.real, ci.imag], rtol=1e-9, atol=1e-12, method="DOP853")
        lnz = -ni - b*float(sp_ph(ni))/2
        lnP.append(2*lk + np.log(sol.y[0, -1]**2 + sol.y[1, -1]**2) - 2*lnz)
    lnP = np.array(lnP)
    ns = np.empty(nk); als = np.empty(nk)
    for i in range(nk):
        m = np.abs(lnk - lnk[i]) < 1.6
        co = np.polyfit(lnk[m] - lnk[i], lnP[m], 3); ns[i] = 1 + co[2]; als[i] = 2*co[1]
    epsx = 3*(np.interp(n_ex, ng, Y[0])**2 + np.interp(n_ex, ng, Y[1])**2)
    dval = np.exp(np.interp(n_ex, ng, Y[3])) - 1
    return lnk, ns, als, epsx, dval

p_("(0) Denetim: tek döngü (n_s = 1 beklenir) ve kuvvet yasası duvarı q = 175 (n_s = 0,9682, α_s = 0 beklenir)")
lnk, ns, als, epsx, dval = spectrum("yok", 0, 20.0)
i = len(lnk)//2; p_(f"   tek döngü: n_s = {ns[i]:.5f}, α_s = {als[i]:+.1e}, ε = {epsx[i]:.5f}")
lnk, ns, als, epsx, dval = spectrum("kuvvet", 175.0, 20.0)
i = len(lnk)//2; p_(f"   kuvvet yasası q = 175: n_s = {ns[i]:.5f}, α_s = {als[i]:+.1e}, ε = {epsx[i]:.5f}")

p_("\n(1) Kritik yarıçap duvarı: kip çözümünden n_s(k); n_s = 0,9682 olan ölçekte kayma ve vadinin konumu")
p_("     k_w    n_s        α_s (kip)     α_s (zarf, kritik48)   d = R/R_c − 1    ε (arka plan)    Planck Δχ²     1σ içinde mi (−0,0115…+0,0018)")
zarf = {2: -0.01517, 3: -0.01134, 4: -0.00903, 6: -0.00638, 10: -0.00397, 20: -0.00196}
res = {}
for kw in [2, 3, 4, 6, 10, 20]:
    # zarf hesabındaki pivot ln s değerinden 26 birim zayıf bağlaşım yönünde başla (≈ 6,6 e-kat a)
    n = brentq(lambda x: 1 + 2*s2*x*(s2*x - b)/(2*x*x - 2) - 0.9682, 1.5, 2.0); r = (2 - n)/(3 - n); d = r*kw/(4 - r*kw)
    lsp = np.log(kw/4) - ((kw + 1)*np.log(d) - 5*np.log1p(d))
    lnk, ns, als, epsx, dval = spectrum("kritik", float(kw), lsp + 30.0, Ntot=12.0)
    if not (ns.min() < 0.9682 < ns.max()):
        p_(f"    {kw:3d}   n_s aralığı [{ns.min():.4f}, {ns.max():.4f}] — pivot aralık dışında"); continue
    j = np.where((ns[:-1] - 0.9682)*(ns[1:] - 0.9682) < 0)[0][0]
    w = (0.9682 - ns[j])/(ns[j+1] - ns[j]); ip = lambda arr: arr[j] + w*(arr[j+1] - arr[j])
    a_s = ip(als); res[kw] = (a_s, ip(dval))
    ok = "evet" if -0.0115 <= a_s <= 0.0018 else "hayır"
    p_(f"    {kw:3d}   0.9682    {a_s:+.5f}       {zarf[kw]:+.5f}             {ip(dval):.4f}          {ip(epsx):.4f}        {dchi(a_s):+6.2f}         {ok}")
p_("   (kip çözümü, eğim hızlı değişirken arka planın gecikmesini ve yerel formülün ötesindeki düzeltmeleri içerir)")
p_(f"   Planck 2018 kayma uyumumuz: α_s = {prof['summary']['RUN'][0]:+.4f} ({prof['summary']['RUN'][1]:+.4f} … {prof['summary']['RUN'][2]:+.4f})")
open("./kritik48b_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
