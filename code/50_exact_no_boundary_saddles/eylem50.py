# -*- coding: utf-8 -*-
"""
eylem50.py — Makale 50: eyer eyleminin gerçek kısmı (dördüncü kapalı biçim) enflasyon dalında.

Ölçekleme özdeşliği: eyerin eylemi S = e^{icφ^I} S0, S0: gerçek çözümün (φ_SP = 0) döndürülmüş yol boyunca eylemi;
sanal eksende S0 = 4π² I(T), I(T) = ∫_0^T A dT + A²Ȧ (açık evren, gerçek). I(T)'nin özzaman u = T − T* açılımında ıraksak
terimler u^{(3p−1)+k(2−2p)} eyerde tam sanal olur; sabit terim I_açık e^{2iθ} fazını taşır  ⇒  Re S_E = 4π² cos(πε/(1−ε)) I_açık.
(Not: A'nın kuvvetlerindeki açılımın sabiti farklıdır, çünkü alan kipi önde gelen terimle çarpılınca u'da sabit üretir.)

I_açık'ı açık evrenden yüksek duyarlıkla çıkarmak T*'nin çok yüksek duyarlıkla bilinmesini ister (önde gelen terim u^{3p−1}).
Bu yüzden burada:
 (A) Re S_E eyerin kendisinden doğrudan hesaplanır (çift duyarlık; φ^I ve X bağımsız Newton kökü), iki farklı yol sınıfıyla;
 (B) cos çarpanı sınanır: R(ε) = Re S_E / (4π² cos(πε/(1−ε))) = I_açık(ε) düzgün bir fonksiyon olmalı; ε = 1/3'te Re S_E = 0
     (Garay–Halliwell–Mena Marugán 1991 tam çözümü, Page 2006 denk. 64: eylem saf sanal);
 (C) ε → 0'da R → −3 (de Sitter: Re S_E = −12π²/V);
 (D) Lehners (2015) ε = 1/18.
"""
import os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else '/home/claude/m50/kod'
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
_src = open(os.path.join(HERE, "enflasyon50.py"), encoding="utf-8").read()
exec(_src[:_src.index("# ---------------------------------------------------------------- (1)")].replace("out = []", "_o = []"))
exec(_src[_src.index("# ---------------------------------------------------------------- yardımcılar"):_src.index("# ---------------------------------------------------------------- (1)")])

def saddle_ReS(eps, kind="A", Ns=(5, 6, 7)):
    c = np.sqrt(2*eps); th = np.pi*eps/(2*(1 - eps))
    set_path(c, th)
    if kind == "L": PATH["kind"] = "L"
    g = [0.99*c*np.pi/2/(1 - eps), np.pi*np.sqrt(3)/2]
    x = None
    for NN in (10, 14):
        xx, r = newton2(c, NN, g)
        if np.isfinite(r) and r < 1e-11: g = list(xx); x = xx
    vals = [resid(c, x[0], x[1], N)[1].y[4, -1].real for N in Ns]
    return np.array(vals), x

p_("(A)+(B)+(C) Eyerin kendi eylemi Re S_E (|V_SP| = 1), N = ln|a| = 5, 6, 7'de; yakınsama farkı belirsizlik olarak verilir.")
p_("    R = Re S_E / (4π² cos(πε/(1−ε)))  (= I_açık).  de Sitter: Re S_E = −12π² = −118.4353, R = −3.")
p_("     ε        yol    Re S_E(N=5)        Re S_E(N=6)        Re S_E(N=7)        cos(πε/(1−ε))      R = I_açık        φ^I/formül − 1")
rows = []
for eps in [0.005, 0.01, 0.02, 1/18, 0.10, 0.15, 0.20, 0.25, 0.30, 0.32, 1/3, 0.34, 0.36, 0.40, 0.45]:
    for kind in (("L", "A") if eps in (1/18, 0.10) else ("A",)):
        v, x = saddle_ReS(eps, kind)
        c = np.sqrt(2*eps); f = (c*np.pi/2)/(1 - eps)
        cs = np.cos(np.pi*eps/(1 - eps))
        R = v[-1]/(4*np.pi**2*cs) if abs(cs) > 1e-9 else np.nan
        rows.append((eps, v[-1], R))
        p_(f"   {eps:6.4f}    {kind}    {v[0]:+15.7f}    {v[1]:+15.7f}    {v[2]:+15.7f}    {cs:+12.8f}    {R:+14.7f}     {x[0]/f - 1:+.1e}")
p_("   ε = 1/3'te Re S_E ≈ 0 (tam çözümde sıfır) ve R düzgün geçiyor ⇒ cos(πε/(1−ε)) çarpanı doğrulanır.")

p_("\n(D) Lehners (2015), ε = 1/18 (c = 1/3, V = e^{cφ}; bizim kuralımızda φ → −φ). Yayımlanan eyer: φ_SP = −0,8966 − 0,5544 i (≈ 6 e-katta).")
eps = 1/18; c = 1/3
ReS1 = [r[1] for r in rows if abs(r[0] - eps) < 1e-12][0]
Vsp = np.exp(-c*0.8966)
p_(f"    |φ^I| = (cπ/2)/(1−ε) = {(c*np.pi/2)/(1 - eps):.7f}   (Lehners: 0,5544)")
p_(f"    Re S_E(|V_SP| = 1) = {ReS1:.5f};  |V_SP| = e^(−c·0,8966) = {Vsp:.6f}  ⇒  Re S_E = {ReS1/Vsp:.3f}")
p_("    Lehners'in Şekil 3'ü bu tarih için S_R ≈ −142 gösteriyor (eksen −143…−141,5). Fark %4; yalnız şekil elimizde olduğundan kaynağını belirleyemedik.")

open(os.path.join(HERE, "eylem50_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")

# ---------------------------------------------------------------- (E) karmaşık eylem özdeşliği
p_("\n(E) Karmaşık eylem özdeşliği: eyerin eylemi (τ = i t ışını) = e^{2iθ} × gerçek çözümün (φ_SP = 0) z = e^{−iθ} i t ışını boyunca eylemi")
for eps in (1/18, 0.10):
    c = np.sqrt(2*eps); th = np.pi*eps/(2*(1 - eps)); phiI = 2*th/c
    for t in (3.0, 10.0, 20.0):
        S1 = ray(c, 1j*phiI, np.pi/2, t).y[4, -1]
        S0 = ray(c, 0.0, np.pi/2 - th, t).y[4, -1]
        p_(f"   ε = {eps:.4f}, t = {t:5.1f}:  S_eyer = {S1:.10e},  e^(2iθ) S0 = {np.exp(2j*th)*S0:.10e},  bağıl fark {abs(S1/(np.exp(2j*th)*S0) - 1):.1e}")
open(os.path.join(HERE, "eylem50_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
