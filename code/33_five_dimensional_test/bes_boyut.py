"""H31 / 5B tarama: brane Friedmann denklemleri 5B Israel baglanti kosullarindan (Binetruy-Deffayet-Langlois,
Shiromizu-Maeda-Sasaki), RS ayarli gerilim +-sigma, Schwarzschild-AdS bulk (Weyl/karanlik isinim C):
   pozitif brane : a+'^2 = C + Gam+ (1 + eps+)      eps = rho/(2 sigma)
   negatif brane : a-'^2 = C - Gam- (1 - eps-)      (kendi isinimi itici; rho > 2 sigma'da isaret degisir)
konformal zaman, a=1 carpismada, Gam = (8piG/3) rho a^4.  eps+- = h * Gam+-/c^2,  h = c^2 l^2 / 4.
Carpisma oncesi bos braneler: a+-' = -+ c  (C = c^2).  Carpisma kurali: ayrilma hizi a+' - a-' = 2 g c (g sabit; 5B rapidite kurali icin bkz. bulk.py).
Not: h < 1/4 olmali (bulk ufku), bkz. bulk.py.
Uretim: Gam+- = mu c^2 (Delta+-/c)^2,  Delta+ = a+'(0+) + c,  Delta- = a-'(0+) - c  (kirilma)."""
import json, numpy as np
from scipy.optimize import brentq

def cozum(mu, h, g=1.0):
    """oz-tutarli q = S/(2c); S = a+' + a-'. Dondurur: listesi (q, N-/N+, a+', a-', C')"""
    out = []
    def f(q):
        S = 2*q                                    # c = 1 birimi
        dp, dm = (S + 2*(1+g))/2, (S - 2*(1+g))/2  # Delta+- / c
        Gp, Gm = mu*dp**2, mu*dm**2
        Geff = Gp*(1 + h*Gp) + Gm*(1 - h*Gm)
        return 2*g*S - Geff                        # (a+'-a-')(a+'+a-') = Geff
    qs = np.linspace(1e-4, 30, 6000); v = np.array([f(q) for q in qs])
    for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]:
        q = brentq(f, qs[i], qs[i+1]); S = 2*q
        dp, dm = (S + 2*(1+g))/2, (S - 2*(1+g))/2
        ap, am = (S + 2*g)/2, (S - 2*g)/2
        Gp = mu*dp**2; C2 = ap**2 - Gp*(1 + h*Gp)
        out.append(dict(q=q, oran=(dm/dp)**2, ap=ap, am=am, C=C2, eps_m=h*mu*dm**2, eps_p=h*Gp))
    return out

OUT = {}
print('1) Dusuk enerji (h=0): 5B baglanti kosullari moduli cozumunu veriyor mu?')
for q0 in (1.5, 2.0, 3.0):
    mu = 2*q0/(q0**2 + 4)
    s = cozum(mu, 0.0)
    print(f'   mu={mu:.4f}: q cozumleri = {[round(x["q"],4) for x in s]}, a+\'={[round(x["ap"],3) for x in s]}, a-\'={[round(x["am"],3) for x in s]}'
          f'  (moduli: a+\'={q0+1:.3f}, a-\'={q0-1:.3f} c birimi)')
print('   oz-tutarlilik: mu(q) = 2q/(q^2+4), en buyuk deger 1/2, q=2 de (ayna tam bos)')

print('\n2) Yon: her cozumde Delta+ - Delta- = 2(1+g)c > 0  ->  pozitif brane kazanir; tarama:')
say = 0; ters = 0
for h in (0, 0.01, 0.05, 0.1, 0.2):
    for g in (1.0, 0.5, 0.0):
        for mu in np.linspace(0.02, 0.6, 30):
            for s in cozum(mu, h, g):
                say += 1; ters += s['oran'] >= 1
print(f'   {say} oz-tutarli cozum, pozitif brane kaybettigi: {ters}')

print('\n3) KMA penceresi (N-/N+ < 0.045, donma q>g) ve yuksek enerji duzeltmesi h:')
for g in (1.0, 0.5):
    for h in (0.0, 0.01, 0.1):
        mus = np.linspace(0.05, 0.7, 261); ok = []; mumax = 0
        for mu in mus:
            s = cozum(mu, h, g)
            if s: mumax = mu
            if any(x['oran'] < 0.045 and x['q'] > g for x in s): ok.append(mu)
        rec = dict(g=g, h=h, mu_min=min(ok) if ok else None, mu_max=max(ok) if ok else None, mu_cozum_max=mumax)
        OUT.setdefault('pencere', []).append(rec)
        w = (max(ok)-min(ok))/max(ok) if ok else 0
        print(f'   g={g} h={h:4}: mu penceresi = [{rec["mu_min"]:.3f}, {rec["mu_max"]:.3f}] (goreli genislik {100*w:.0f}%),'
              f'  oz-tutarli cozum var: mu <= {mumax:.3f}' if ok else f'   g={g} h={h}: pencere yok')

print('\n4) Bulk kutlesi (Weyl terimi) carpismada: C\' = (q^2+1)c^2 - (Gam+ - Gam-)/2  (g=1, h=0, analitik)')
for q0 in (1.3, 2.0, 3.0):
    mu = 2*q0/(q0**2+4); Gp, Gm = mu*(q0+2)**2, mu*(q0-2)**2; C2 = q0**2 + 1 - (Gp - Gm)/2
    print(f'   q={q0}: C\'/C = {C2:.3f}')
    OUT.setdefault('bulk', []).append(dict(q=q0, C_oran=C2))
print('\n5) Negatif branenin kendi isinimi: rho_- > 2 sigma esigi (eps_- > 1) cozumlerde asiliyor mu?')
mx = 0
for h in (0.01, 0.05, 0.1, 0.2):
    for mu in np.linspace(0.02, 0.6, 60):
        for s in cozum(mu, h):
            if s['oran'] < 0.045: mx = max(mx, s['eps_m'])
print(f'   KMA ile uyumlu cozumlerde en buyuk eps_- = {mx:.3f}  (esik 1)')
OUT['eps_m_max_KMA'] = mx
json.dump(OUT, open('bes_boyut.json', 'w'), indent=1)
