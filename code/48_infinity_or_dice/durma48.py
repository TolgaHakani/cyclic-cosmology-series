# -*- coding: utf-8 -*-
"""
durma48.py — Makale 48 hazırlığı: "dilatonun durması" sınaması.

LMT'nin düzgün çarpışması, duvardan yansıdıktan sonra saf −ê_T hareketi ister (CY hacmi sabit: dilaton durmuş). Bu, duvara tam
θ = 30° ile varmak demektir. Sınama: (a) eğim senaryolarının her biri duvara hangi açıyla varır, çarpışmada V_CY ∝ |t|^(−κ)
üssü nedir; (b) tek döngü Casimir enerjisi CY'nin kendi Kaluza–Klein ölçeğine bağlanırsa (V ∝ −m_CY⁴ ∝ −s^{-2} t^{-2}; SS
yarıçapı serbest kalıp genel hacim yarıçapını izlerse) yörünge 30°'ye döner mi, ne kadar önce serbest kalmalı?
Kanonik (P, u) düzlemi, duvar u = 0;  ln s = P/√2 + (3/2) ln cosh w,  ln t = P/√2 − ½ ln cosh w,  w = 2u/√6.
"""
import numpy as np
from scipy.integrate import solve_ivp
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
S6 = np.sqrt(6.0)
e_s = np.array([0.5, np.sqrt(3)/2]); e_T = np.array([np.sqrt(3)/2, -0.5])

def grads(u, n, m):
    """V ∝ −s^{-n} t^{-m}:  c_P, c_u = −∂ ln|V|/∂(P, u)"""
    th = np.tanh(2*u/S6)
    return (n + m)/np.sqrt(2), (n*1.5 - m*0.5)*(2/S6)*th
def rhs(nn, y, n, m):
    X1, X2, u, P, lnk = y
    eps = 3*(X1*X1 + X2*X2); Y2 = X1*X1 + X2*X2 - 1.0
    c1, c2 = grads(u, n, m)
    return [-X1*(eps - 3) + np.sqrt(1.5)*c1*Y2, -X2*(eps - 3) + np.sqrt(1.5)*c2*Y2, -S6*X2, -S6*X1, eps - 1]
def wall(nn, y, n, m): return y[2]
wall.terminal = True; wall.direction = -1
def far(nn, y, n, m): return y[2] - 60.0
far.terminal = True; far.direction = 1

def to_collision(state, n, m):
    """duvara kadar git, yansıt, son kinasyon yönünü ve κ'yı bul"""
    sol = solve_ivp(rhs, [0, 600], state, args=(n, m), events=[wall], rtol=1e-11, atol=1e-13, method="DOP853")
    X1a, X2a, ua, Pa, lk = sol.y_events[0][0]
    th_arr = 60 - np.degrees(np.arctan2(X2a, X1a))
    st = [X1a, -X2a, 1e-12, Pa, lk]; nb = 1
    while True:
        s2 = solve_ivp(rhs, [0, 600], st, args=(n, m), events=[wall, far], rtol=1e-11, atol=1e-13, method="DOP853")
        if len(s2.t_events[0]) and nb < 20:
            X1b, X2b, ub, Pb, lk = s2.y_events[0][0]; st = [X1b, -X2b, 1e-12, Pb, lk]; nb += 1
        else:
            X1f, X2f = s2.y[0, -1], s2.y[1, -1]; break
    v = np.array([-X1f, -X2f]); v /= np.linalg.norm(v)
    kap = np.sqrt(2/3)*np.sqrt(2)*(v@e_s)
    return th_arr, kap, nb, (v@e_s, v@e_T), sol.y_events[0][0][4]

p_("(a) Duvara varış açısı ve çarpışmanın düzgünlüğü (V_CY ∝ |t|^(−κ); düzgün çarpışma κ = 0)")
def kappa_kin(th):
    t = np.radians(th); vin = -(np.cos(t)*e_s + np.sin(t)*e_T); vout = vin*np.array([1, -1])
    return np.sqrt(2/3)*np.sqrt(2)*(vout@e_s)
for lab, th in [("LMT düzgün çözümü (saf kinasyon, 30°)", 30.0), ("yön eğimi (saf kinasyon, 28,931°)", 28.931),
                ("yön eğimi 1σ kenarları", 28.821), ("", 29.040)]:
    p_(f"   {lab:42s} θ_varış = {th:7.3f}°   κ = {kappa_kin(th):+.4f}")
for lab, n in [("tek döngü ölçekleme (n = 2, θ = 0)", 2.0), ("sabit eğimli potansiyel (n = 1,9766, θ = 0)", 1.9766)]:
    c = n*np.sqrt(2); X = c/S6
    th, kap, nb, comp, _ = to_collision([X*e_s[0], X*e_s[1], 28.0, 0.0, 0.0], n, 0.0)
    p_(f"   {lab:42s} θ_varış = {th:7.3f}°   κ = {kap:+.4f}   (duvar teması {nb}; son yön ê_s {comp[0]:+.3f}, ê_T {comp[1]:+.3f})")
p_("   κ ≠ 0 iken duvar ile çarpışma arasında CY hacmi (t_duvar/t_çarp)^κ kat değişir:")
for kap in [0.0215, 0.483]:
    p_(f"      κ = {kap}: zaman oranı 1e5 → ×{1e5**kap:.2f};  1e10 → ×{1e10**kap:.2f};  1e20 → ×{1e20**kap:.3g}")

p_("\n(b) Casimir enerjisi CY ölçeğine bağlanırsa: V ∝ −s^{-2} t^{-2} (n = m = 2; ölçekleme yönü tam 30°, ε = 16/3)")
c2 = np.sqrt(8 + 8/3); X = c2/S6; d30 = np.cos(np.radians(30))*e_s + np.sin(np.radians(30))*e_T
th, kap, nb, comp, _ = to_collision([X*d30[0], X*d30[1], 28.0, 0.0, 0.0], 2.0, 2.0)
p_(f"   ölçekleme çekicisinden başlayınca: θ_varış = {th:.3f}°, κ = {kap:+.4f} (duvar teması {nb}; son yön ê_s {comp[0]:+.4f}, ê_T {comp[1]:+.4f})")
p_("   Bu potansiyelin en derin yeri duvarın kendisidir (s·t, χ = 0'da en küçük): yörünge duvara yapışır, defalarca seker ve duvar")
p_("   boyunca kayar (negatif gerilimli bran bükülme çarpanının sıfırında kalır); çarpışma düzgün değildir.")
p_("   Serbest kalma: yörünge tek döngü dilaton çekicisinde (θ = 0) gelir; u = u_s'de T bağlılığı açılır (V sürekli).")
p_("     u_s      ξ_s      duvara kalan e-kat (k)    ilk varış θ    duvar teması      κ")
X0 = 2*np.sqrt(2)/S6
rows = []
for us in [0.5, 1.0, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2.0, 3.0, 6.0, 12.0]:
    sol = solve_ivp(rhs, [0, 600], [X0*e_s[0], X0*e_s[1], 28.0, 0.0, 0.0], args=(2.0, 0.0),
                    events=[lambda nn, y, n, m: y[2] - us], rtol=1e-11, atol=1e-13, method="DOP853")
    st = list(sol.y_events[0][0]); lk0 = st[4]
    th, kap, nb, comp, lk1 = to_collision(st, 2.0, 2.0)
    xi = 1 - np.tanh(2*us/S6)**1.5; rows.append((us, kap, nb))
    p_(f"    {us:5.2f}   {xi:8.1e}        {lk1 - lk0:8.2f}            {th:7.3f}°        {nb if nb < 20 else '≥20':>4}        {kap:+.4f}")
from scipy.optimize import brentq
def kap_of(us):
    sol = solve_ivp(rhs, [0, 600], [X0*e_s[0], X0*e_s[1], 28.0, 0.0, 0.0], args=(2.0, 0.0),
                    events=[lambda nn, y, n, m: y[2] - us], rtol=1e-11, atol=1e-13, method="DOP853")
    return to_collision(list(sol.y_events[0][0]), 2.0, 2.0)[1]
grid = np.linspace(1.0, 2.0, 201); kv = np.array([kap_of(x) for x in grid])
ok = np.abs(kv) < 0.0215
p_(f"   ince tarama u_s ∈ [1, 2] (201 nokta): κ aralığı [{kv.min():+.3f}, {kv.max():+.3f}]; |κ| < 0,0215 olan nokta sayısı: {ok.sum()}"
   + (f" (u_s ∈ [{grid[ok].min():.3f}, {grid[ok].max():.3f}])" if ok.any() else ""))
jumps = np.where(np.abs(np.diff(kv)) > 0.2)[0]
p_(f"   κ'nın sıçradığı yerler (tek temastan çok temasa geçiş): u_s ≈ {', '.join(f'{grid[j]:.3f}' for j in jumps) if len(jumps) else 'yok'}")
p_("   => CY ölçekli Casimir terimi dilatonu durdurmaz: geç açılırsa etkisizdir (κ ≈ +0,2…+0,5), erken açılırsa yörüngeyi duvara")
p_("      yapıştırır (κ = −0,58). Düzgün çarpışma ancak serbest kalma anının ince ayarıyla çıkar.")
open("./durma48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
