# -*- coding: utf-8 -*-
"""Makale 48 hazırlık — potansiyelin kaynağı (öncelik).

Çerçeve: heterotik sicim, Scherk–Schwarz (SS) ile kendiliğinden süpersimetri kırılması.
  Tek döngü (Coudarchet–Fleming–Partouche 2018, denk. 2.3–2.6):  V_1 = (n_F − n_B) v M⁴,  M = Einstein çerçevesi SS ölçeği.
  M_E = M_s,E / R_str,  M_s,E² = M_Pl²/s   →   V_1 ∝ (n_F − n_B) s^-2 R_str^-4.
  ILS (2014): sabit ε'da tam ölçekten bağımsızlık ⇔ Ω² ∝ V (Ω²: entropik alanın kinetik çarpanı).
  S-aksiyonu: Ω² = K_SS̄ ∝ s^-2 (ağaç düzeyi, tam).  ⇒ Ω² ∝ V_1 kendiliğinden.

E1  Serbest SS yarıçapları (n daire) için b/c = 1/(1 + 2/n) < 1 (mavi) — yarıçap sabitlenmeli.
E2  Kayma teoremi: δn ∝ s^-k türü her düzeltme |α_s| ≈ 0,044·k verir.
E3  Güç yasası sabitleme taraması: tüm döngü düzeyleri aynı R^-4 bağlılığını taşır → büyük R'de güç yasasıyla sabitleme yok.
E4  Sabit-ξ ışınları (heterotik M-kuramı, homojen K): her aksiyon için b = √2 → b = c ekpirozla bağdaşmaz.
E5  Sabitlenmiş yarıçapın birimi: R sicim / 11B / Planck biriminde sabit → n = 2 / 4/3 / 0. Karışık sabitleme
    R* ∝ s^-δ_R → n = 2 − 4δ_R; gözlenen için δ_R ve 11B-birimli sertlik payı.
E6  İşaret ve tutarlılık: n_F − n_B < 0 (bozon fazlası) gerekir; e^{-s} anlıkhal katkısının geçiş noktası.
Çıktı: potkaynak48_cikti.txt
"""
import numpy as np
from scipy.optimize import brentq
out = []; p_ = out.append
r2, r3 = np.sqrt(2), np.sqrt(3)
NS, SNS = 0.9682, 0.0032
def ns_an(b, c):
    p = 2/c**2; n = (p - b/c)/(1 - p); return 4 - abs(2*n - 1)
def ns_n(n):  # m = 0, b = 2√2, c = √2 n
    return ns_an(2*r2, r2*n)

p_("E0  Tek döngü SS potansiyeli: V ∝ (n_F−n_B) s^-2 R_str^-4 ; S-aksiyonu Ω² ∝ s^-2  ⇒  Ω² ∝ V  ⇒  n_s = 1 (tam)")
p_(f"    denetim: n = 2 → n_s = {ns_n(2.0):.6f}")

# E1 serbest yarıçaplar: αΦ = φ_c/√2 − (1/n)Σ ln R_i ; α² = 1/2 + 1/n ; V ∝ e^{4αΦ}
p_("\nE1  Serbest SS yarıçapları (Coudarchet vd. α = √(1/2 + 1/n)):")
for n in (1, 2, 3, 6, 100):
    al = np.sqrt(0.5 + 1/n); c = 4*al; b = 2/al
    p_(f"    n={n:3d}: c = 4α = {c:.3f}, b_eff = 2/α = {b:.3f}, b/c = {b/c:.3f}, n_s = {ns_an(b, c):.3f}")
p_("    => her n için b/c = n/(n+2) < 1 (mavi). SS yarıçap(lar)ı H'den ağır sabitlenmeli; o zaman m = 0, n = 2 tam.")

# E2 kayma teoremi
p_("\nE2  Kayma teoremi: n_etkin = 2 − δn(s), δn ∝ s^-k")
nreq = brentq(lambda x: ns_n(x) - NS, 1.8, 2.0); dn = 2 - nreq
for k in (1.0, 0.5, 0.15, 0.1, 0.05):
    # dδn/dφ_S = −√2 k δn ; dc/dφ = √2 dδn/dφ ; α_s ≈ −0,94 dc/dφ (Makale 47)
    al = 0.94*r2*r2*k*dn
    p_(f"    k={k:4.2f}: |α_s| ≈ {al:.4f}  ({'Planck 1σ içinde' if al < 0.0067 else ('2σ içinde' if al < 0.0179 else 'DIŞLANIR')})")
p_(f"    gerekli δn = {dn:.4f}. Tamsayı döngü katkıları (k = 1) ve 1/s'li eşik düzeltmeleri dışlanır;")
p_("    sapma neredeyse SABİT bir üs olmalı (k ≲ 0,15): ör. ln s türü (k_etkin = 1/ln s, ln s ≳ 7) ya da sabit kesirli üs.")

# E3 iki terimli vadi: V = −A s^-2 R^-4 + B s^-a R^-γ  (radyon r = ln R kanonik)
p_("\nE3  Güç yasası sabitleme: ikinci terim B s^-a R^-γ (B>0, γ>4 gerekir: küçük R'de itici)")
p_("    Coudarchet vd.: her döngü düzeyinde KK kulesi katkısı ∝ M⁴ ∝ R^-4 (aynı üs) → γ = 4, minimum yok.")
best = []
a1 = np.array([2*r2, 4.0])
for a in (0, 1, 2, 3, 4):
    for g in (5, 6, 8, 10, 12):
        a2 = np.array([r2*a, float(g)])
        d = a2 - a1; t = -(a1 @ d)/(d @ d); P = a1 + t*d     # orijinden doğruya dikme ayağı
        c = np.linalg.norm(P); b = 2*r2*P[0]/c
        if 0 < t < 1 and c > np.sqrt(6):
            best.append((a, g, c, b/c, ns_an(b, c)))
p_("     a  γ    c      b/c    n_s   (yalnız vadisi var ve ekpirotik olanlar)")
for a, g, c, bc, ns in best:
    p_(f"     {a}  {g:2d}  {c:.3f}  {bc:.4f}  {ns:.3f}")
p_("    => vadi yalnız a < 2 için oluşuyor ve hepsi güçlü mavi; a = 2 (aynı döngü düzeyi) vadisiz. Kesirli a ile de n_s = 0,968 yakalanmıyor (aşağıda nan).")
p_("    DÜZELTME (sabit48.py): yukarıdaki süzgeç (0<t<1) yalnız iki NEGATİF terimin vadisini arar. Negatif sürücü + POZİTİF duvar")
p_("    için kararlı vadi t*<0 dalındadır; orada δ = (a−2)/(γ−4), b/c = 1/(1−2δ) ve a>2 kırmızı verir. Ayrıntı: sabit48_cikti.txt.")
# hedef çözüm: gereken kesirli a
def need_a(g):
    def f(a):
        a2 = np.array([r2*a, float(g)]); d = a2 - a1; t = -(a1 @ d)/(d @ d); P = a1 + t*d
        c = np.linalg.norm(P)
        if not (0 < t < 1) or c <= np.sqrt(6): return 1.0
        b = 2*r2*P[0]/c; return ns_an(b, c) - NS
    try: return brentq(f, 1.0, 1.999)
    except ValueError: return np.nan
p_("    gözlenen n_s için gereken (kesirli) a: " + ", ".join(f"γ={g}: a={need_a(g):.3f}" for g in (5, 6, 8, 12)))

# E4 sabit-ξ ışınları
p_("\nE4  Heterotik M-kuramı K = −3 ln[s^{4/3} − (s−y)^{4/3}] homojen: K(λs, λy) = K − 4 ln λ")
p_("    Işın boyunca u^T(∂²K)u = 4 → G_uu = 2 → ψ = √2 ln λ; aksiyon metriği ∝ λ^-2 → her aksiyon için b = √2.")
for q in (2, 3, 4, 5):
    c = q/r2; b = r2
    p_(f"    V ∝ λ^-{q}: c = {c:.3f} (ekpiroz: {c > np.sqrt(6)}), b/c = {b/c:.3f}, n_s = {ns_an(b, c) if c > np.sqrt(6) else float('nan'):.3f}")
p_("    => sabit-ξ yolu b = c ile ekpirozu birlikte veremez; dışlanır.")

# E5 sabitlenmiş yarıçapın birimi
p_("\nE5  SS yarıçapının hangi birimde sabitlendiği: R_str ∝ s^-δ_R → n = 2 − 4δ_R")
for lab, dR in (("sicim birimi", 0.0), ("11B birimi (R_11 sabit, t sabit)", 1/6), ("4B Planck birimi", 0.5)):
    n = 2 - 4*dR; c = r2*n
    p_(f"    {lab:34s}: δ_R = {dR:.4f} → n = {n:.3f}, c = {c:.3f}, " + (f"n_s = {ns_n(n):.3f}" if c > np.sqrt(6) else "ekpiroz yok"))
dRreq = dn/4
p_(f"    gözlenen n_s için δ_R = {dRreq:.5f}: sicim birimine yakın, 11B birimine doğru %{100*dRreq/(1/6):.1f}'lik karışım.")
p_("    Karışım, iki sabitleyici sertliği aynı s-kuvvetiyle ölçeklenirse SABİT kalır (kayma yok); ölçeklenmezse E2 kaymasına düşer.")

# E6 işaret ve geçiş
p_("\nE6  İşaret ve geçiş")
p_("    Benakli (2026) denk. 17.13: bozon kulesi kaymasız, fermiyon kulesi kaymış → V_D < 0. Kütlesiz düzeyde n_B > n_F gerekir.")
p_("    Fraiman vd. (2024): O(16)×O(16) S¹'de taşyonsuz maksimal zenginleşme noktalarının hepsi Λ > 0 ve kararsız;")
p_("    Λ < 0 bölgeleri açılma sınırlarına yakın. => Kararlı (tüm Narain moduli'de minimum) ve Λ_1 < 0 nokta: AÇIK SORUN.")
for s in (5, 10, 20, 30, 50):
    ratio = np.exp(-s)*s**2      # anlıkhal / tek döngü (katsayılar O(1) kabul)
    p_(f"    s = {s:3d}: e^-s / s^-2 = {ratio:.2e}")
s_x = brentq(lambda s: np.exp(-s)*s**2 - 1e-3, 3, 60)
p_(f"    Tek döngü baskınlığı s ≳ {s_x:.1f} (anlıkhal/tek döngü < 1e-3, O(1) katsayı); daha güçlü bağlaşımda e^-s terimi")
p_("    ekpirozu bitirir — 'ilk ateşe' geçişin doğal yeri.")

open("potkaynak48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
