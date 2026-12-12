"""Makale 27: konformal sınırdan geçen karanlık ışınım / dark radiation through the conformal boundary."""
import numpy as np, json
OMG_G = 2.4728e-5; h = 0.675; Or_std = OMG_G * (1 + 0.2271 * 3.044) / h**2; OL = 0.69; Om = 0.31; Oc = 0.1175 / h**2
out = {}
# 1) yapıştırma sabiti kayması / shift of the gluing constant: c^2 = Omega_r,tot / Omega_L
for dN in (0.06, 0.28, 0.33):
    fr = 0.2271 * dN / (1 + 0.2271 * 3.044)
    out['dN_%.2f' % dN] = dict(dOr_over_Or=fr, dc_over_c=np.sqrt(1 + fr) - 1)
    print('ΔN_eff=%.2f: ΔΩ_r/Ω_r=%.4f, Δc/c=%.4f' % (dN, fr, np.sqrt(1 + fr) - 1))
# 2) Makale 22 sınırı iki sektörle / Paper 22 bound with mirror radiation: S_max = Ox_max * c, c = sqrt(Or/OL)
Ox_max = 0.0365
for dN in (0.0, 0.28):
    Or = Or_std * (1 + 0.2271 * dN / (1 + 0.2271 * 3.044)); S = Ox_max * np.sqrt(Or / OL)
    out['S_max_dN_%.2f' % dN] = S; print('ΔN=%.2f: S_vis+S_mir < %.3e (r < %.2e of Ω_m)' % (dN, S, S / Om))
# 3) geç Hawking ışınımı / late Hawking radiation in the bridge frame: energy weight W ∝ M a_ev, ln a_ev = H_L t_ev
YR = 3.15576e7; H_L = 67.5e3 / 3.0856776e22 * np.sqrt(OL) * YR    # 1/yr
t_sun = 2.1e67                                                   # yr, (M/Msun)^3 (Page 1976, foton+graviton)
rows = []
for M in (1e6, 1e9, 1e10):
    tev = t_sun * M**3; lna = H_L * tev
    for eps in (1e-6, 1e-3, 1e-2, 1e-1):
        adv = np.log(1 + eps) + H_L * t_sun * M**3 * ((1 + eps)**3 - 1)   # ln(W1/W2), M1 = M(1+eps)
        rows.append(dict(M=M, eps=eps, ln_a_ev=lna, ln_advantage=adv))
    print('M=%.0e Msun: t_ev=%.1e yr, ln a_ev=%.2e ; 1%% heavier -> ln advantage %.2e' % (M, tev, lna, [r for r in rows if r['M'] == M and r['eps'] == 1e-2][0]['ln_advantage']))
out['hawking'] = rows
# CMB'ye göre baskınlık / dominance over the CMB in the bridge frame for M=1e10 Msun, f_BH = 1e-3 of matter
lnratio = np.log(1e-3 * Om / Or_std) + H_L * t_sun * 1e30
out['ln_dominance_over_CMB_M1e10'] = lnratio; print('late Hawking radiation / CMB in bridge frame: ln ratio %.2e' % lnratio)
# 4) CMB-S4 öngörüsü / forecast: sigma(N_eff)=0.03 -> x bound at 2 sigma
out['x_S4'] = (0.06 / 6.14)**0.25; print('CMB-S4: x < %.2f' % out['x_S4'])
json.dump(out, open('isinim.json', 'w'), indent=1, default=float)
