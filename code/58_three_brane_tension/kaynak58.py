# -*- coding: utf-8 -*-
"""kaynak58.py — Kenar potansiyeli zayıf bağlaşımlı sicim dilinde.
4B Einstein çerçevesi: V ∝ s^{−n} t^{−m};  heterotik değişkenler: s = v⁶/g², t = v²  (v: iç yarıçap/ℓ_s, g: 10B sicim bağlaşımı), L³ = g² = t³/s.
Sicim çerçevesinde 4B enerji yoğunluğu ρ = M_s⁴ g^a v^b ise  V ∝ ρ (g²/v⁶)² = s^{−(a+4)/2} t^{(3a+b)/2}:   n = (a+4)/2,  m = −(3a+b)/2.
Tip I (SO(32) S-duali; g_I = 1/g, v_I² = v²/g; s, t aynı): Dp/Op gerilimi ρ = M_I⁴ g_I^{−1} v_I^{p−3}  ⇒  V ∝ g_I³ v_I^{p−15},  g_I = (s/t³)^{1/2}, v_I² = (s/t)^{1/2}.
ε = n² + m²/3;  θ = atan(m/(√3 n));  ölçekleme çözümünde n_s = 4 − 2√3 cos θ (ε → 3)."""
import numpy as np, os
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
def row(name, n, m):
    n, m = Fr(n), Fr(m); eps = float(n*n + m*m/3); th = np.degrees(np.arctan2(float(m), np.sqrt(3)*float(n))); d = np.sqrt(float((n - Fr(3, 2))**2 + (m - Fr(3, 2))**2/3))
    p_(f"   {name:58s} (n, m) = ({str(n):>4s}, {str(m):>4s});  ε = {eps:5.2f};  θ = {th:5.1f}°;  uzaklık = {d:.2f}")
p_("(1) Heterotik sicim çerçevesi: ρ = M_s⁴ g^a v^b")
for name, a, b in (("küre (ağaç): H-akısı, H² ~ v⁻⁶", -2, 0), ("küre: iç eğrilik, −R ~ v⁻²", -2, 4), ("küre: 2-çevrime sarılı NS5 gerilimi", -2, 2), ("simit (tek ilmek): süpersimetrisiz vakum enerjisi ~ v⁶", 0, 6),
                   ("simit: Scherk–Schwarz Casimir ~ v⁻⁴", 0, -4), ("simit: hacimden bağımsız M_s⁴", 0, 0), ("g⁻¹ mertebesi, hacimden bağımsız  [HEDEF]", -1, 0), ("g⁻¹ mertebesi, ~ v²", -1, 2), ("g⁻¹ mertebesi, ~ v⁶", -1, 6)):
    row(name, Fr(a + 4, 2), -Fr(3*a + b, 2))
p_("(2) Tip I çerçevesi (aynı s, t): p-zar / yönlendirme düzlemi gerilimi, disk mertebesi")
for p in (9, 7, 5, 3):
    # V ∝ (s/t³)^{3/2} (s/t)^{(p−15)/4}
    es = Fr(3, 2) + Fr(p - 15, 4); et = -Fr(9, 2) - Fr(p - 15, 4); row(f"p = {p} (iç uzayda {p-3} boyut)", -es, -et)
p_("(3) Hedefin eşdeğer yazımları: −m32 M_s² = −g m32² (W0 sabit) = −M_s⁴/g (sicim çerçevesi, hacimden bağımsız) = −M_I⁴/g_I (tip I)")
p_("(4) Tek parametreli aile V ∝ −m32 M_s² L^γ = −M_s⁴ g^{−1+2γ/3}:  n = 3/2 + γ/3, m = 3/2 − γ, ε − 3 = 4γ²/9")
for g in (0.0420, 0.0477, 0.0506, 0.0544, 0.0661):
    n = 1.5 + g/3; m = 1.5 - g; eps = n*n + m*m/3; ns = 1 + 2*(-2*g/3 + 4*g*g/9)/(2 + 4*g*g/9); p_(f"   γ = {g:.4f}: ε − 3 = {eps-3:.5f}; n_s = {ns:.4f}; g'nin üssü −1 + 2γ/3 = {-1+2*g/3:.4f}  (−n_s = {-ns:.4f})")
p_("(5) Koşma, γ'nın biçimine göre (k-e-kat başına ileriye doğru d ln g/dN = +0,0332, d ln L/dN = +0,0221; 1 − n_s = 0,0318):")
t = 0.0318
p_(f"   sabit γ (saf kuvvet): α_s = 0;   γ_etkin ∝ g^k: α_s = −k (1 − n_s) 0,0332 = {-t*0.0332:+.1e} k;   γ_etkin ∝ L^(−k): α_s = +k (1 − n_s) 0,0221 = {t*0.0221:+.1e} k;   logaritmik (1 + γ ln L): α_s = +(3/2)(1 − n_s)² 0,0221 = {1.5*t*t*0.0221:+.1e}")
open(os.path.join(here, "kaynak58_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
