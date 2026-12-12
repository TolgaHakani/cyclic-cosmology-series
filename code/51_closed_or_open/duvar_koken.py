# -*- coding: utf-8 -*-
"""
duvar_koken.py — H48 Hipotez 1: kırmızı eğimi veren duvarın kökeni. Aday türlerinin aynı ölçütle karşılaştırılması.
V(s,R) = −A s⁻² R⁻⁴ + W(s,R).  Vadi: ∂_R V = 0.  Zarf: n_etkin = −d ln|V|/d ln s.
Eğim: n_s − 1 = 2n(n−2)/(n²−1)  (Makale 48, eş. ns, c = √2 n, b = 2√2).
Zaman ↔ ölçek: ekpirotik çekicide d ln s/d ln k = −√2·2/(c(1−p)) ≈ −4/3 (n ≈ 2; s büzülmede azalır).
α_s = dn_s/d ln k.  Pivot: n_s = 0,968 olacak biçimde parametre ayarlanır.
Gözlem: ACT DR6 (P-ACT-LB) α_s = 0,0062 ± 0,0052; n_s (CMB-SPA) 0,9679 ± 0,0033.
"""
import numpy as np
from scipy.optimize import brentq
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
A = 1.0
def ns_of_n(n): return 1 + 2*n*(n - 2)/(n*n - 1)
def valley(W, dW, lns):
    """R*(s): 4A s⁻² R⁻⁵ + ∂_R W = 0 (vadi = R'de en küçük; duvarın tepesindeki kök değil);  döndürür (R*, V)."""
    s = np.exp(lns)
    g = lambda lnR: 4*A*s**-2*np.exp(-5*lnR) + dW(s, np.exp(lnR))
    h = getattr(W, "hint", None)
    lo, hi = (-5.0, 12.0) if h is None else (h - 0.7, h + 0.7)
    lnR = brentq(g, lo, hi, xtol=1e-14)
    R = np.exp(lnR)
    return R, -A*s**-2*R**-4 + W(s, R)
def tilt(W, dW, lns, h=1e-4):
    V = lambda x: valley(W, dW, x)[1]
    n = -(np.log(abs(V(lns + h))) - np.log(abs(V(lns - h))))/(2*h)
    return n
def run(W, dW, lns, h=2e-3):
    p = 1/4.0
    dlns_dlnk = -1/(1 - p)*np.sqrt(2)*2/(np.sqrt(2)*2)      # ≈ −4/3
    nsp = ns_of_n(tilt(W, dW, lns + h)); nsm = ns_of_n(tilt(W, dW, lns - h))
    return (nsp - nsm)/(2*h)*dlns_dlnk
def report(lab, W, dW, lns0, extra=""):
    R, V = valley(W, dW, lns0); n = tilt(W, dW, lns0); C = A*np.exp(-2*lns0)*R**-4
    r = W(np.exp(lns0), R)/C
    p_(f"   {lab}: R* = {R:.4g}, r = W/|V_Cas| = {r:.4f}, n = {n:.5f}, n_s = {ns_of_n(n):.4f}, α_s = {run(W, dW, lns0):+.2e} {extra}")

lns0 = np.log(1e3)                              # pivot: s = 1000 (yalnızca birim seçimi; sonuçlar ölçeksiz)
p_("(0) Gerekli koşul: (n_U − 2)·r/(1 − r) ≈ 0,0234 (n_s = 0,968).  r = W/|V_Cas| vadide.")

# (a) güç yasası duvarı (Makale 48): W = B s⁻³ R⁻ᑫ, q = 175
q = 175.0
Bpl = 1.0
W_a = lambda s, R: Bpl*s**-3*R**-q; dW_a = lambda s, R: -q*Bpl*s**-3*R**(-q-1)
p_("\n(a) Güç yasası duvarı (Makale 48): s⁻³ R⁻¹⁷⁵")
report("q = 175", W_a, dW_a, lns0, "(beklenen α_s = 0)")

# (b) üstel duvar: W = B s⁻³ e^{−κR} (ağır durumların Casimir kuyruğu türü). κR* ≈ 175 olacak biçimde B ayarlanır.
p_("\n(b) Üstel duvar s⁻³ e^{−κR}: q_etkin = κR*. Pivotta n_s = 0,968 için gereken q_etkin ve B/A")
for kap in [1.0, 2*np.pi, 20.0]:
    def mk(qt):
        Rs = qt/kap; lnB = np.log(4*A) + lns0 - 5*np.log(Rs) + kap*Rs - np.log(kap)   # vadi pivotta R* = qt/κ
        W = lambda s, R: np.exp(lnB - 3*np.log(s) - kap*R); dW = lambda s, R: -kap*np.exp(lnB - 3*np.log(s) - kap*R)
        W.hint = np.log(Rs)
        return W, dW, lnB
    qt = brentq(lambda qt: ns_of_n(tilt(*mk(qt)[:2], lns0)) - 0.968, 20, 2000)
    W, dW, lnB = mk(qt)
    report(f"κ = {kap:6.3f}", W, dW, lns0, f"q_etkin = κR* = {qt:.1f};  ln(B/A) − ln s = {lnB - lns0:.1f} (B/(A s) ≈ 10^{(lnB - lns0)/np.log(10):.0f})")
p_("   analitik: α_s ≈ (64/9)/(q(q−5)) = " + f"{64/9/(175*170):.1e} (q = 175)")

# (c) yumuşak duvar: n_U = 2 + ε_U, W = B s^{−(2+εU)} R⁻ᑫ, q küçük. Gereken ε_U(q):
p_("\n(c) Yumuşak duvar s^{−(2+ε_U)} R⁻ᑫ (n_U − 2 küçük): r = 4/q; gereken ε_U = 0,0234(1 − r)/r")
for q in [6, 8, 12, 20, 40]:
    r = 4/q; eU = 0.0234*(1 - r)/r
    def nsdiff(eU):
        W = lambda s, R: s**(-(2 + eU))*R**-q; dW = lambda s, R: -q*s**(-(2 + eU))*R**(-q-1)
        return ns_of_n(tilt(W, dW, lns0)) - 0.968
    eU = brentq(nsdiff, eU/3, eU*3)
    W = lambda s, R: s**(-(2 + eU))*R**-q; dW = lambda s, R: -q*s**(-(2 + eU))*R**(-q-1)
    report(f"q = {q:3d}", W, dW, lns0, f"ε_U = {eU:.4f};  R²V_RR/|V_Cas| = 4(q−4) = {4*(q-4)}")

# (d) bir döngü + logaritmik eşik: W = B s⁻² (ln s)^k R⁻ᑫ  ⇒ n_U,etkin = 2 + k/ln s (yürüyen)
p_("\n(d) Bir döngü, logaritmik eşik düzeltmeli duvar s⁻² (ln s)^{−k} R⁻ᑫ: n_U,etkin = 2 + k/ln s (s azaldıkça artar)")
for q in [8, 12, 20]:
    for lns_p in [np.log(50.0), np.log(1e3), np.log(1e5)]:
        def nsdiff(k):
            W = lambda s, R: s**-2*np.log(s)**(-k)*R**-q; dW = lambda s, R: -q*s**-2*np.log(s)**(-k)*R**(-q-1)
            return ns_of_n(tilt(W, dW, lns_p)) - 0.968
        try:
            k = brentq(nsdiff, 1e-3, 0.0234*(1 - 4/q)/(4/q)*lns_p*3)
        except ValueError:
            p_(f"   q = {q}, ln s = {lns_p:.2f}: çözüm yok"); continue
        W = lambda s, R: s**-2*np.log(s)**(-k)*R**-q; dW = lambda s, R: -q*s**-2*np.log(s)**(-k)*R**(-q-1)
        report(f"q = {q:3d}, s = {np.exp(lns_p):8.0f}", W, dW, lns_p, f"k = {k:.3f}")
open("duvar_koken_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
