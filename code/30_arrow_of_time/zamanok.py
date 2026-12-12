"""Makale 30 / Paper 30 — zamanın oku ve sektör seçimi / the arrow of time and sector selection.
(1) Konformal sapma ε(T) ∝ α_s(T)^2 ile kolektif dekoherans: ln|D| ≈ -N(T) ε^2,  N = (aH/H0)^3 ufuk hücresi.
(2) Duyarlılık taraması ε(1 TeV) = 1e-1 ... 1e-16 ve Planck anındaki eşik ε.
(3) Yerel ok: hücre başına parçacık sayısı ve termalleşme Γ = α_s^2 T ile H karşılaştırması ("Bohm penceresi").
(4) Sektör seçiminin tamamlandığı an: son buharlaşmanın sınıra konformal uzaklığı Δη H_Λ = exp(-H_Λ t_ev).
Çıktı / output: zamanok.json
"""
import json
import numpy as np
from scipy.special import zeta

MP = 1.2209e19; T0 = 2.35e-13; H0 = 1.44e-42; TP = 1.2e19          # GeV
HBAR = 6.582e-25                                                    # GeV s
def gs(T): return np.where(np.asarray(T) > 100, 106.75, np.where(np.asarray(T) > 0.15, 61.75, 10.75))
def H(T): return 1.66*np.sqrt(gs(T))*T**2/MP
def aH(T): return T0/T*(3.91/gs(T))**(1/3)*H(T)
def alpha_s(T): return 0.118/(1 + 21/(12*np.pi)*0.118*np.log(T**2/91.19**2))
def eps(T, e1=1e-2): return e1*(alpha_s(T)/alpha_s(1e3))**2
def ncell(T): return (aH(T)/H0)**3
def time_s(T): return 0.301/np.sqrt(gs(T))*MP/T**2*HBAR

out = {}
# (1) ana tablo
tab = []
for T in (TP, 1e16, 1e10, 1e3):
    tab.append(dict(T=T, eps=eps(T), N=ncell(T), lnD=-ncell(T)*eps(T)**2))
out['ana_tablo'] = tab
# (2) duyarlılık
sens = [dict(eps_1TeV=e1, lnD_Planck=-ncell(TP)*eps(TP, e1)**2) for e1 in
        (1e-1, 1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-14, 1e-16)]
out['duyarlilik'] = sens
out['esik_eps_Planck'] = 1/np.sqrt(ncell(TP))
# (3) yerel ok
g = 106.75
npart = lambda T: g*zeta(3)/np.pi**2*(T/H(T))**3
loc = [dict(T=T, N_part=npart(T), Gamma_over_H=alpha_s(T)**2*T/H(T)) for T in
       (TP, 1e18, 1e17, 1e16, 1e15, 1e14)]
out['yerel'] = loc
Ts = np.logspace(19.08, 10, 20000)
Tth = Ts[np.argmax(alpha_s(Ts)**2*Ts/H(Ts) >= 1)]
out['termallesme'] = dict(T=Tth, t_s=time_s(Tth))
T100 = Ts[np.argmax(npart(Ts) >= 100)]
out['N_part_100'] = dict(T=T100, t_s=time_s(T100))
out['t_Planck_s'] = time_s(TP)
# (4) sektör seçimi
H_L = 67.5e3/3.0856776e22*np.sqrt(0.69)*3.15576e7                   # 1/yıl
out['secim'] = [dict(M=M, ln_aev=H_L*2.1e67*M**3) for M in (1e6, 1e10)]
out['tek_hucre_eps2'] = eps(TP)**2

if __name__ == '__main__':
    for k, v in out.items(): print(k, v)
    json.dump(out, open('zamanok.json', 'w'), indent=1)
