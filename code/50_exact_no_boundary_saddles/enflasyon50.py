# -*- coding: utf-8 -*-
"""
enflasyon50.py — Makale 50 hazırlığı: kapalı–açık özdeşliğinin pozitif üstel potansiyele (kuvvet yasası enflasyonu) genişletilmesi.

V(φ) = +e^{−cφ}, ε = c²/2 < 1, M_Pl = 1. Öklidçi O(4) denklemleri (ds² = dτ² + a² dΩ₃²):
    a'' = −(a/3)(φ'² + V),   φ'' = −3(a'/a)φ' + V_φ,   S_E = 4π² ∫ dτ (a³V − 3a)  (kabuk üstü).
Ölçekleme: φ → φ + Δ, τ → e^{cΔ/2} τ, a → e^{cΔ/2} a, S → e^{cΔ} S; karmaşık Δ için de geçerli.

Yöntem: karmaşık τ düzleminde ışınlar boyunca logaritmik değişkenle integrasyon. τ = τ0 e^{s}, s gerçek;
    u = ln a, U = τ a'/a, Φ = φ, P = τ φ',  S.
    du/ds = U,  dU/ds = U − U² − (P² + τ²V)/3,  dΦ/ds = P,  dP/ds = P − 3UP + τ² V_φ,  dS/ds = 4π² τ (a³V − 3a).
Güney kutbu serisi: a = τ − V0τ³/18, φ = φ_SP + V0'τ²/8.

Bölümler:
 (1) Bağımsız kök bulma (ölçekleme simetrisi kullanılmadan): bilinmeyenler φ^I ve dikey Lorentzçi kolun yeri X; yol güney kutbu →
     açık evren doğrultusunda ışın → yay → yatay → dikey kol X + i t; koşullar ln|a| = N'de Im φ = 0, Im a = 0.
 (2) Geç zaman genliği: eyerin a0'ı ile gerçek açık evrenin α_açık'ı; sınıflaşma Im a/Re a.
 (3) Tekillik: gerçek Öklidçi çözümün (φ_SP = 0, τ gerçek) tekil noktası T_HT; eyerde τ_c = T_HT e^{iθ}, θ = cφ^I/2.
 (4) Eyer kulesi k = 1, 2: yay yolu θ_k = (2k+1)θ_0 doğrultusundan; Newton başlangıcı φ^I formülün %0,5 altında, X için
     birkaç tahmin; bulunan kökün hangi k'ya düştüğü ayrıca yazılır.
 (5) ε ↔ 1/ε ikiliği: kökler Makale 48'in bağımsız ekpirotik ayarıyla karşılaştırılır.
 Eylem (Re S_E) eylem50.py'dedir.
"""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else '/home/claude/m50/kod'
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

def rhs(s, y, c, lt0):
    u, U, F, P, S = y
    lt = lt0 + s                                    # ln τ (karmaşık)
    t2V = np.exp(2*lt - c*F)
    a = np.exp(u)
    return [U, U - U*U - (P*P + t2V)/3, P, P - 3*U*P - c*t2V,
            4*np.pi**2*(np.exp(lt + 3*u - c*F) - 3*np.exp(lt + u))]

def start(c, phiSP, tau0):
    V0 = np.exp(-c*phiSP); Vp0 = -c*V0
    a = tau0 - V0*tau0**3/18; ap = 1 - V0*tau0**2/6
    return [np.log(a), tau0*ap/a, phiSP + Vp0*tau0**2/8, Vp0*tau0**2/4, 4*np.pi**2*(V0*tau0**4/4 - 1.5*tau0**2)]

def ray(c, phiSP, beta, tmax, t0=1e-3, npts=None, rtol=1e-12, Nstop=None):
    """τ = t e^{iβ} ışını, t0 → tmax. Nstop verilirse ln|a| = Nstop'ta durur (e-kat sayısı, a ≈ e^N)."""
    tau0 = t0*np.exp(1j*beta)
    y0 = np.array(start(c, phiSP, tau0), dtype=complex)
    smax = np.log(tmax/t0)
    te = None if npts is None else np.linspace(0, smax, npts)
    ev = []
    if Nstop is not None:
        def stop(s, y, *a): return y[0].real - Nstop
        stop.terminal = True; stop.direction = 1; ev = [stop]
    sol = solve_ivp(rhs, [0, smax], y0, args=(c, np.log(tau0)), rtol=rtol, atol=1e-14, method="DOP853", t_eval=te, events=ev)
    return sol

def rhs_L(s, y, c, X):
    """Dikey kol τ = X + i e^{s}: y = (u = ln a, v = a'/a, φ, φ', S); türevler τ'ya göre × dτ/ds."""
    u, v, F, P, S = y
    tau = X + 1j*np.exp(s); dt = 1j*np.exp(s)
    V = np.exp(-c*F)
    return [v*dt, (-(P*P + V)/3 - v*v)*dt, P*dt, (-3*v*P - c*V)*dt, 4*np.pi**2*(np.exp(3*u)*V - 3*np.exp(u))*dt]

def Lpath(c, phiI, X, N, npts=None, t0=1e-3, rtol=1e-12):
    """Güney kutbu → gerçek eksende X'e → dikey Lorentzçi kol; ln|a| = N'de durur."""
    phiSP = 1j*phiI
    sgn = 1.0 if X >= 0 else -1.0
    tau0 = sgn*t0
    y = np.array(start(c, phiSP, tau0), dtype=complex)        # (ln a, τa'/a, φ, τφ', S)
    if abs(X) > t0:
        s1 = solve_ivp(rhs, [0, np.log(abs(X)/t0)], y, args=(c, np.log(tau0 + 0j)), rtol=rtol, atol=1e-14, method="DOP853")
        y = s1.y[:, -1]; tauX = X
    else:
        tauX = tau0
    u, U, F, Pp, S = y
    y2 = np.array([u, U/tauX, F, Pp/tauX, S], dtype=complex)
    # dikey kolda τ = X + i e^{s}; başlangıç s = ln(t0) (τ ≈ X + i t0, ihmal edilebilir kayma)
    def stop(s, y, *a): return y[0].real - N
    stop.terminal = True; stop.direction = 1
    sA = np.log(t0)
    # τ = tauX'ten X + i t0'a küçük adım: doğrusal
    s0 = solve_ivp(lambda q, yy: np.array(rhs_L(0, yy, c, 0))*0 + np.array(_lin(q, yy, c, tauX, t0)), [0, 1], y2,
                   rtol=rtol, atol=1e-14, method="DOP853")
    y3 = s0.y[:, -1]
    sB = np.log(1e300)
    te = None
    sol = solve_ivp(rhs_L, [sA, 700.0], y3, args=(c, tauX.real if np.iscomplexobj(tauX) else tauX), rtol=rtol, atol=1e-14,
                    method="DOP853", events=[stop], dense_output=npts is not None)
    return sol

def _lin(q, y, c, tauX, t0):
    u, v, F, P, S = y
    dt = 1j*t0
    V = np.exp(-c*F)
    return [v*dt, (-(P*P + V)/3 - v*v)*dt, P*dt, (-3*v*P - c*V)*dt, 4*np.pi**2*(np.exp(3*u)*V - 3*np.exp(u))*dt]

def rhs_H(q, y, c, Y, X):
    """Yatay kol τ = q X + i Y, q: 0 → 1."""
    u, v, F, P, S = y
    dt = X
    V = np.exp(-c*F)
    return [v*dt, (-(P*P + V)/3 - v*v)*dt, P*dt, (-3*v*P - c*V)*dt, 4*np.pi**2*(np.exp(3*u)*V - 3*np.exp(u))*dt]

def Upath(c, phiI, X, N, Y, t0=1e-3, rtol=1e-12, dense=False):
    """Güney kutbu → sanal eksende iY → yatay X + iY → dikey Lorentzçi kol; ln|a| = N'de durur."""
    s1 = ray(c, 1j*phiI, np.pi/2, Y, t0=t0, rtol=rtol)
    u, U, F, Pp, S = s1.y[:, -1]; tau = 1j*Y
    y = np.array([u, U/tau, F, Pp/tau, S], dtype=complex)
    s2 = solve_ivp(rhs_H, [0, 1], y, args=(c, Y, X), rtol=rtol, atol=1e-14, method="DOP853")
    y = s2.y[:, -1]
    def stop(s, yy, *a): return yy[0].real - N
    stop.terminal = True; stop.direction = 1
    return solve_ivp(rhs_L, [np.log(Y), 700.0], y, args=(c, X), rtol=rtol, atol=1e-14, method="DOP853",
                     events=[stop], dense_output=dense)

def rhs_A(psi, y, c, R):
    """Yay τ = R e^{iψ}."""
    u, v, F, P, S = y
    tau = R*np.exp(1j*psi); dt = 1j*tau
    V = np.exp(-c*F)
    return [v*dt, (-(P*P + V)/3 - v*v)*dt, P*dt, (-3*v*P - c*V)*dt, 4*np.pi**2*(np.exp(3*u)*V - 3*np.exp(u))*dt]

def Apath(c, phiI, X, N, R, psi0, t0=1e-3, rtol=1e-12, dense=False):
    """Güney kutbu → ψ0 doğrultusunda R'ye → R yarıçaplı yayla saat yönünde π/2'ye (τ = iR) → yatay X + iR → dikey kol."""
    s1 = ray(c, 1j*phiI, psi0, R, t0=t0, rtol=rtol)
    u, U, F, Pp, S = s1.y[:, -1]; tau = R*np.exp(1j*psi0)
    y = np.array([u, U/tau, F, Pp/tau, S], dtype=complex)
    s2 = solve_ivp(rhs_A, [psi0, np.pi/2], y, args=(c, R), rtol=rtol, atol=1e-14, method="DOP853")
    y = s2.y[:, -1]
    s3 = solve_ivp(rhs_H, [0, 1], y, args=(c, R, X), rtol=rtol, atol=1e-14, method="DOP853")
    y = s3.y[:, -1]
    def stop(s, yy, *a): return yy[0].real - N
    stop.terminal = True; stop.direction = 1
    return solve_ivp(rhs_L, [np.log(R), 700.0], y, args=(c, X), rtol=rtol, atol=1e-14, method="DOP853",
                     events=[stop], dense_output=dense)

PATH = {"kind": "L", "Y": None}
def resid(c, phiI, X, N):
    if PATH["kind"] == "L": sol = Lpath(c, phiI, X, N)
    elif PATH["kind"] == "U": sol = Upath(c, phiI, X, N, PATH["Y"])
    else: sol = Apath(c, phiI, X, N, PATH["R"], PATH["psi0"])
    return np.array([sol.y[2, -1].imag, np.sin(sol.y[0, -1].imag)]), sol

def newton2(c, N, g, tol=1e-13, h=1e-6, itmax=40):
    """(φ^I, X) için sönümlü Newton; Jacobi sonlu farkla."""
    x = np.array(g, dtype=float)
    for _ in range(itmax):
        r = resid(c, x[0], x[1], N)[0]
        J = np.empty((2, 2))
        for k in range(2):
            d = np.zeros(2); d[k] = h
            J[:, k] = (resid(c, x[0] + d[0], x[1] + d[1], N)[0] - r)/h
        dx = -np.linalg.solve(J, r)
        lim = np.array([0.05*abs(x[0]) + 1e-3, 0.2])
        sc = np.max(np.abs(dx)/lim)
        if sc > 1: dx = dx/sc
        x = x + dx
        if np.max(np.abs(dx)) < tol: break
    r = resid(c, x[0], x[1], N)[0]
    return x, np.max(np.abs(r))

def imphi_late(c, phiI, N):
    sol = ray(c, 1j*phiI, np.pi/2, 1e300, Nstop=N)
    return sol.y[2, -1].imag, sol

# ---------------------------------------------------------------- yardımcılar
def real_HT(c, thr=1e-9):
    """Gerçek Öklidçi çözüm (φ_SP = 0): a → 0 tekil noktası. a³ doğrusal sıfıra gider; a = thr'de doğrusal dış değerleme."""
    def f(t, y):
        a, ad, ph, phd = y
        V = np.exp(-c*ph)
        return [ad, -(a/3)*(phd*phd + V), phd, -3*ad/a*phd - c*V]
    t0 = 1e-4; y0 = [t0 - t0**3/18, 1 - t0**2/6, -c*t0**2/8, -c*t0/4]
    def ev(t, y): return y[0] - thr
    ev.terminal = True; ev.direction = -1
    s = solve_ivp(f, [t0, 100], y0, events=[ev], rtol=1e-13, atol=1e-18, method="DOP853")
    return s.t[-1] - s.y[0, -1]/(3*s.y[1, -1])

def set_path(c, th):
    """Yay yolu: güney kutbu → ψ0 = π/2 + θ doğrultusunda R = 1,6 T_HT → yay → iR → yatay → dikey.
    θ yalnız yolun biçimini (tekil noktanın hangi yanından geçileceğini) seçer; kök bulma koşulları formül içermez."""
    PATH["kind"] = "A"; PATH["R"] = 1.6*real_HT(c); PATH["psi0"] = np.pi/2 + th

def late_fit(tt, aa, p):
    """a^{1/p} = k (t − t*) + d t^{3−2p} + e t^{5−4p}: a0 = k^p, t*."""
    q = aa**(1/p)
    B = np.vstack([tt, np.ones_like(tt), tt**(3 - 2*p), tt**(5 - 4*p)]).T
    co, *_ = np.linalg.lstsq(B, q, rcond=None)
    return co[0]**p, -co[1]/co[0]

# ---------------------------------------------------------------- (1)
p_("(1) Bağımsız kök bulma (ölçekleme simetrisi kullanılmadan).")
p_("    Bilinmeyenler φ^I ve X; koşullar ln|a| = N'de Im φ = 0 ve Im a = 0. Yol: güney kutbu → yay (tekil noktanın uzak yanından)")
p_("    → dikey Lorentzçi kol X + i t. Başlangıç tahmini: ilk iki ε'da yavaş yuvarlanma (φ^I = cπ/2, X = π√3/2), sonra önceki")
p_("    köklerden doğrusal dış değerleme (formül kullanılmaz).")
p_("     ε        c        φ^I(N=10)          φ^I(N=14)          φ^I(N=18)          (cπ/2)/(1−ε)       bağıl fark(18)   X(18)      θ (derece)")
eps_list = [0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 1/3, 0.36, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80]
root = {}; Xr = {}; hist = []
for eps in eps_list:
    c = np.sqrt(2*eps); f = (c*np.pi/2)/(1 - eps); th = np.pi*eps/(2*(1 - eps))
    if eps == 0.50:
        root[eps] = np.nan; Xr[eps] = np.nan
        p_(f"   {eps:5.3f}   {c:6.4f}   (θ = 90°: tekil nokta τ_c = i T_HT doğrudan Lorentzçi eksen üzerinde; komşu ε'lardan sürdürülür)")
        continue
    set_path(c, th)
    if len(hist) < 2:
        g0 = [c*np.pi/2, np.pi*np.sqrt(3)/2]
    else:
        (e1, r1, x1), (e2, r2, x2) = hist[-2], hist[-1]
        w = (eps - e2)/(e2 - e1)
        g0 = [r2 + w*(r2 - r1), x2 + w*(x2 - x1)]
    rr = []
    for NN in (10, 14, 18):
        sol_, res_ = newton2(c, NN, g0)
        if not np.isfinite(res_) or res_ > 1e-11:
            sol_ = [np.nan, np.nan]
        else:
            g0 = list(sol_)
        rr.append(sol_)
    root[eps] = rr[-1][0]; Xr[eps] = rr[-1][1]
    if np.isfinite(rr[-1][0]): hist.append((eps, rr[-1][0], rr[-1][1]))
    p_(f"   {eps:5.3f}   {c:6.4f}   {rr[0][0]:16.13f}   {rr[1][0]:16.13f}   {rr[2][0]:16.13f}   {f:16.13f}   {rr[2][0]/f - 1:+.2e}      {rr[2][1]:+8.4f}   {np.degrees(th):8.3f}")
p_("   Not: ε = 1/3 Garay–Halliwell–Mena Marugán (1991) tam çözülebilir noktasıdır (Page'in β² = 1'i); orada c φ^I = π/2 tamdır.")

# ---------------------------------------------------------------- (2)
p_("\n(2) Geç zaman genliği: eyerde a ≈ a0 (t − t*)^p, gerçek açık evrende A ≈ α (T − T*)^p; p = 1/ε")
p_("    (a^{1/p} = k(t − t*) + d t^{3−2p} + e t^{5−4p} uydurması, ln|a| = 14…18 aralığında 40 nokta)")
p_("     ε      a0 (eyer)              α (açık)               a0/α − 1     sınıflaşma: Im a/Re a (N=6, 12, 18)")
for eps in eps_list:
    if not np.isfinite(root.get(eps, np.nan)): continue
    c = np.sqrt(2*eps); p = 1/eps; phiI = root[eps]; X = Xr[eps]; th = np.pi*eps/(2*(1 - eps))
    set_path(c, th)
    sol = resid(c, phiI, X, 18)[1]
    s_end = sol.t[-1]
    sold = Apath(c, phiI, X, 18, PATH["R"], PATH["psi0"], dense=True)
    uu = sold.sol(np.linspace(sold.t[0], sold.t[-1], 4000))[0]
    ss = np.linspace(s_end - 4*eps, s_end, 40)
    Y = sold.sol(ss); tt = np.exp(ss); aa = np.exp(Y[0]).real
    a0, ts = late_fit(tt, aa, p)
    so = ray(c, 0.0, np.pi/2, 1e300, Nstop=18)
    Te = 1e-3*np.exp(so.t[-1])
    so2 = ray(c, 0.0, np.pi/2, Te, npts=None)
    so3 = solve_ivp(rhs, [0, so2.t[-1]], so2.y[:, 0], args=(c, np.log(1e-3*np.exp(1j*np.pi/2))), rtol=1e-12, atol=1e-14,
                    method="DOP853", dense_output=True)
    sT = np.linspace(so2.t[-1] - 4*eps, so2.t[-1], 40)
    AA = np.exp(so3.sol(sT)[0] - 1j*np.pi/2).real; TT = 1e-3*np.exp(sT)
    al, Ts = late_fit(TT, AA, p)
    ir = [np.interp(NN, uu.real, uu.imag) for NN in (6, 12, 18)]
    p_(f"   {eps:5.3f}   {a0:.12e}   {al:.12e}   {a0/al - 1:+.1e}     {np.tan(ir[0]):+.1e} {np.tan(ir[1]):+.1e} {np.tan(ir[2]):+.1e}")

# ---------------------------------------------------------------- (3)
p_("\n(3) Tekillik: gerçek Öklidçi çözüm (φ_SP = 0, τ gerçek) T_HT'de a → 0 (Hawking–Turok tipi; a ∝ (T_HT − τ)^{1/3}).")
p_("    Eyerde (kök bulunan φ^I ile) τ = r e^{iθ} ışını boyunca doğrusal (log olmayan) değişkenlerle integrasyon; |a| = 1e-9'da")
p_("    a³'ün doğrusal dış değerlemesiyle r_c (karmaşık çıkarsa sanal kısmı ışından sapmayı gösterir). Öngörü: r_c = T_HT, θ = πε/(2(1−ε)).")
def sing_on_ray(c, phiSP, th, rmax, thr=1e-9):
    e = np.exp(1j*th)
    def f(r, y):
        a = y[0] + 1j*y[1]; ad = y[2] + 1j*y[3]; ph = y[4] + 1j*y[5]; phd = y[6] + 1j*y[7]
        V = np.exp(-c*ph)
        d = np.array([ad, -(a/3)*(phd*phd + V), phd, -3*ad/a*phd - c*V])*e
        return [d[0].real, d[0].imag, d[1].real, d[1].imag, d[2].real, d[2].imag, d[3].real, d[3].imag]
    t0 = 1e-4*e; V0 = np.exp(-c*phiSP); Vp0 = -c*V0
    a = t0 - V0*t0**3/18; ad = 1 - V0*t0**2/6; ph = phiSP + Vp0*t0**2/8; phd = Vp0*t0/4
    y0 = [a.real, a.imag, ad.real, ad.imag, ph.real, ph.imag, phd.real, phd.imag]
    def ev(r, y): return np.hypot(y[0], y[1]) - thr
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(f, [1e-4, rmax], y0, events=[ev], rtol=1e-13, atol=1e-18, method="DOP853")
    y = sol.y[:, -1]; a = y[0] + 1j*y[1]; ad = (y[2] + 1j*y[3])*e
    return sol.t[-1] - a/(3*ad), sol.status
p_("     ε       T_HT (gerçek eksen)     r_c (eyer, θ ışını)          r_c/T_HT − 1    Im r_c")
for eps in [0.02, 0.10, 0.25]:
    c = np.sqrt(2*eps); THT = real_HT(c); phiI = root[eps]; th = c*phiI/2
    rc, st = sing_on_ray(c, 1j*phiI, th, 1.05*THT)
    p_(f"   {eps:5.3f}   {THT:.13f}       {rc.real:.13f}            {rc.real/THT - 1:+.1e}        {rc.imag:+.1e}")
p_("   (θ kök bulunan φ^I'dan alınır: θ = cφ^I/2; ışın dışındaki bir tekil nokta Im r_c ≠ 0 ya da erken durma verirdi. ε ≳ 0,3'te ışın")
p_("    integrasyonu tekil noktaya yaklaşırken çok sertleşiyor (dakikalar içinde bitmiyor); bu ε'lar tabloya alınmadı.)")
p_("   (ε > 1/2'de τ_c ikinci çeyreğe geçer ve Lorentzçi yolun tekil noktanın uzak yanından dolanmasını gerektirir; bkz. (1).)")

# ---------------------------------------------------------------- (4)
p_("\n(4) Eyer kulesi: c φ^I_k = (2k+1) π ε/(1−ε), k = 1, 2 (yay yolu θ_k = (2k+1)θ_0 doğrultusundan). Newton kökü:")
p_("    Başlangıç: φ^I = 0,995 × formül; X için sırayla (2k+1)·π√3/2, k−1 kökünün X'i × (2k+1)/(2k−1), 12, 13,5.")
p_("    k_bulunan = (φ^I/φ^I_0 − 1)/2: kökün gerçekte hangi k'ya düştüğü (başka bir köke yakınsama böyle görülür).")
p_("     ε      k     φ^I (kök, N=14)      (2k+1)(cπ/2)/(1−ε)   bağıl fark   k_bulunan    X")
X0 = np.pi*np.sqrt(3)/2
for eps in [0.02, 0.05, 0.10]:
    c = np.sqrt(2*eps); th0 = np.pi*eps/(2*(1 - eps)); f0 = (c*np.pi/2)/(1 - eps); Xprev = X0
    for k in (1, 2):
        thk = (2*k + 1)*th0; set_path(c, thk); f = (2*k + 1)*f0
        x = [np.nan, np.nan]
        for Xg in [(2*k + 1)*X0, Xprev*(2*k + 1)/(2*k - 1), 12.0, 13.5]:
            g0 = [0.995*f, Xg]; ok = True
            for NN in (10, 14):
                xx, rr_ = newton2(c, NN, g0)
                if np.isfinite(rr_) and rr_ < 1e-11: g0 = list(xx)
                else: ok = False; break
            if ok: x = g0; break
        if np.isfinite(x[0]):
            Xprev = x[1]
            p_(f"   {eps:5.3f}   {k}     {x[0]:16.13f}     {f:16.13f}     {x[0]/f - 1:+.1e}     {(x[0]/f0 - 1)/2:6.3f}    {x[1]:+.4f}")
        else:
            p_(f"   {eps:5.3f}   {k}     (yakınsamadı)        {f:16.13f}")

# ---------------------------------------------------------------- (5)
p_("\n(5) ε ↔ 1/ε ikiliği: φ^I(ε) = −φ^I(1/ε). Ekpirotik değerler Makale 48'in bağımsız ayarından (yarat48_ekp.py): ε = 4, 5, 6, 8, 10.")
ekp = {4.0: -1.48094, 5.0: -1.2418, 6.0: -1.0883, 8.0: -0.8976, 10.0: -0.7805}
p_("     ε (enfl.)   φ^I (kök, bu çalışma)    1/ε     φ^I (Makale 48)     toplam")
for eps in [0.25, 0.20, 0.10]:
    if eps in root:
        p_(f"     {eps:5.3f}       {root[eps]:+.8f}         {1/eps:5.1f}    {ekp[1/eps]:+.5f}           {root[eps] + ekp[1/eps]:+.1e}")
open(os.path.join(HERE, "enflasyon50_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
