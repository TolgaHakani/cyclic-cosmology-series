"""Makale 26: tek ayna mı iki ayna mı? — sayısal sınamalar.
1) Ayna brane ışınımı: ΔN_eff(x), x = T'/T. BBN çağında g'=7.25 → ΔN = 4.14 x^4; CMB çağında ΔN = 6.14 x^4 (Berezhiani).
   BBN sınırı Makale 24'ten: δ = 7ΔN/43, -0.084<δ<0.054 (%95) → ΔN < 0.33. Planck: N_eff = 2.99 ± 0.17 → ΔN < 0.28 (%95, tek yanlı yaklaşık).
2) Bileşim: f_miras + f_ısıl + f_brane = 1; dissipatif/akustik bileşen sınırı f_brane ≲ 0.05 (muhafazakâr), x ≲ 0.2 ise daha gevşek.
3) Kısa mesafe: brane aralığı d ≲ 52 μm (Lee+2020). 4) r: ekpirotik r ≈ 0; bugünkü r < 0.036; LiteBIRD/CMB-S4 σ(r) ~ 1e-3."""
import numpy as np, json
dN_bbn_max = 43 * 0.054 / 7
x_bbn = (dN_bbn_max / 4.14)**0.25
dN_cmb_max = 0.28                                # Planck 2018: N_eff = 2.99 ± 0.17
x_cmb = (dN_cmb_max / 6.14)**0.25
out = dict(dN_bbn_max=dN_bbn_max, x_max_bbn=x_bbn, dN_cmb_max=dN_cmb_max, x_max_cmb=x_cmb,
           dN_at_x02=6.14 * 0.2**4, f_br_conservative=0.05, d_max_micron=52, r_now=0.036, sigma_r_future=1e-3)
print('BBN (Paper 24): ΔN_eff < %.2f → x < %.2f ;  CMB: ΔN_eff < %.2f → x < %.2f ;  x=0.2 gives ΔN=%.4f' % (dN_bbn_max, x_bbn, dN_cmb_max, x_cmb, out['dN_at_x02']))
json.dump(out, open('brane.json', 'w'), indent=1)
