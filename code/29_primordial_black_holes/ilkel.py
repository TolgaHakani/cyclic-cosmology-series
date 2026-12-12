"""Makale 29: ayna sektör neden kara delik bakımından fakir? — sayısal tahminler.
A) PBH tekeli: radyasyon çağında çöküş eşiği δ_c ≈ 0.45 (toplam yoğunluk). Ayna sektör ρ'/ρ = x^4 payıyla, kendi dalgalanmasıyla
   δ_toplam = x^4 δ' ≥ δ_c için δ' ≥ δ_c / x^4 gerekir.
B) Erken kütle çekimi güçlenmesi (RS): A' / A = x^4.
C) Ayna BBN helyum kesri: donma T'_f = T_f x^(-2/3) (genişleme bizim ışınımca belirlenir), T_f = 0.75 MeV (Y = 0.249'a kalibre);
   döteryum darboğazı T' = 0.075 MeV, zaman t = 1.32 s (T/MeV)^-2, nötron ömrü 879 s.
D) Ayna yeniden birleşmesi: 1 + z'_rec = (1 + z_rec)/x.
E) Ufuk kütlesi: M_H ≈ 1e5 M_sun (t / 1 s) → QSO1 tohumu (5e7 M_sun) için oluşum zamanı."""
import numpy as np, json
Q, Tf, tau = 1.293, 0.75, 879.0
def Yp(x):
    Tfp = Tf * x**(-2 / 3); np0 = np.exp(-Q / Tfp)
    t_D = 1.32 / (0.075 / x)**2
    npD = np0 * np.exp(-t_D / tau)
    return 2 * npD / (1 + npD), Tfp, t_D
out = {'Y_ours': Yp(1.0)[0], 'rows': []}
print('our sector Y = %.3f' % out['Y_ours'])
for x in (0.1, 0.2, 0.3, 0.46):
    Y, Tfp, tD = Yp(x)
    r = dict(x=x, Y_mirror=Y, Tf_mirror=Tfp, t_D=tD, A_ratio=x**4, delta_needed=0.45 / x**4, zrec_mirror=1091 / x - 1)
    out['rows'].append(r)
    print("x=%.2f: Y'=%.3f (T'_f=%.2f MeV, t_D=%.1f s), A'/A=%.3g, δ' needed=%.1f, z'_rec=%.0f" % (x, Y, Tfp, tD, x**4, 0.45 / x**4, 1091 / x - 1))
out['t_form_QSO1_seed_s'] = 5e7 / 1e5
print('QSO1-mass PBH (5e7 Msun) forms at t ≈ %.0f s if horizon-mass' % out['t_form_QSO1_seed_s'])
json.dump(out, open('ilkel.json', 'w'), indent=1)
