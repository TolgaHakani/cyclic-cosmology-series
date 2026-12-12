"""Makale 25: kütle çekimi yükselticileri / gravity amplifiers — sayısal sınamalar.
Doğal birimler GeV (ħ=c=k_B=1). M_P = 1.2209e19 GeV."""
import numpy as np, json
MP = 1.2209e19
def gstar(T):                                   # basit g*(T) / simple effective dof
    return np.where(T > 100, 106.75, np.where(T > 0.15, 61.75, np.where(T >= 1e-3, 10.75, 3.36)))
def rho(T): return np.pi**2 / 30 * gstar(T) * T**4      # GeV^4
out = {}
# 1) RS brane: G_eff/G = 1 + rho/(2 lam)
T_bbn = 1e-3                                    # 1 MeV
d95 = 0.054                                     # Makale 24, %95 üst sınır (yalnızca BBN)
lam_min = rho(T_bbn) / (2 * d95)                 # GeV^4
out['RS'] = dict(lam_min_GeV4=float(lam_min), lam_min_MeV=float(lam_min**0.25 * 1e3),
                 corr_BBN_tabletop=float(rho(T_bbn) / (2 * 1e3**4)))
# ikiye katlanma sıcaklığı / doubling temperature, lam = (1 TeV)^4
Ts = np.logspace(-4, 19, 2000); amp = 1 + rho(Ts) / (2 * 1e12)
T2 = Ts[np.argmax(amp >= 2)]
out['RS'].update(T_double_GeV=float(T2), amp_at_GUT=float(1 + rho(1e16) / (2e12)), amp_at_Planck=float(1 + rho(MP) / 2e12))
print('RS: BBN bound lambda > (%.2f MeV)^4 ; tabletop lambda=(1 TeV)^4 -> correction at 1 MeV = %.1e ; doubling at T=%.0f GeV ; GUT x%.1e ; Planck x%.1e'
      % (out['RS']['lam_min_MeV'], out['RS']['corr_BBN_tabletop'], T2, out['RS']['amp_at_GUT'], out['RS']['amp_at_Planck']))
# 2) ADD (n=2, R <= 30 micron): yatay ufuk R'ye eşit olduğunda / horizon equals R
R_inv = 1.97327e-16 / 30e-6                     # GeV (ħc / R)
T_R = np.sqrt(R_inv * MP / (1.66 * np.sqrt(106.75)))
out['ADD'] = dict(R_micron=30, T_horizon_equals_R_GeV=float(T_R))
print('ADD n=2, R=30 μm: horizon = R at T ≈ %.1f TeV; normalcy temperature bound T* ≲ few MeV (KK overproduction)' % (T_R / 1e3))
# 3) Kuantum gücü Q ve konformal ağırlık / quantum strength and conformal weight
H0 = 67.5 / 3.0856776e19; tP = 5.391247e-44
out['Q_today_log10'] = float(np.log10((H0 * tP)**2))
# 4) Zamansı/uzaysı imza simetrisi / signature symmetry: H^2 ∝ rho(1 + s rho/rho_c)
x = np.logspace(-3, 1, 400)
out['sym'] = dict(x=list(x), GR=list(x), space=list(x * (1 + x)), time=list(np.clip(x * (1 - x), 0, None)))
json.dump(out, open('yukseltec.json', 'w'), indent=1)
