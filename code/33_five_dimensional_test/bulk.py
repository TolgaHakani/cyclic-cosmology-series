"""H31 / 5B bulk: branelerin arasi Schwarzschild-AdS5,  ds^2 = -f dt^2 + dr^2/f + r^2 dx^2,  f = r^2/l^2 - M/r^2.
Brane r = a (olcek carpani), Israel: f + rdot^2 = r^2/l^2 (1 +- rho/sigma)^2  ->  brane Friedmann (bes_boyut.py).
Birimler: a=1 carpismada, gelis ayrilma egimi c=1, l = 2 sqrt(h).  Once M = c^2 = 1, sonra M = C'.
Carpisma kurali (5B): carpisma noktasinda bulk goreli rapiditesi korunur (sikistirilmis Milne):
   theta = asinh(rdot_+/sqrt f) - asinh(rdot_-/sqrt f),  theta_out = theta_in.
Bu kural esneklik g'yi belirler (4B'de g=1 radyon momentumundan geliyordu)."""
import json, numpy as np
from scipy.optimize import fsolve, brentq
from scipy.integrate import solve_ivp

def kur(mu, h, q0=2.0):
    l2 = 4*h; fin = 1/l2 - 1.0
    if fin <= 0: return None                               # carpisma ufkun icinde
    th_in = 2*np.arcsinh(1/np.sqrt(fin))
    def denk(x):
        S, d = x; ap, am = (S + d)/2, (S - d)/2
        Dp, Dm = ap + 1, am - 1; Gp, Gm = mu*Dp**2, mu*Dm**2
        e1 = d*S - (Gp*(1 + h*Gp) + Gm*(1 - h*Gm))
        Cp = ap**2 - Gp*(1 + h*Gp); fout = 1/l2 - Cp
        if fout <= 0: return [e1, 10.0]
        e2 = np.arcsinh(ap/np.sqrt(fout)) - np.arcsinh(am/np.sqrt(fout)) - th_in
        return [e1, e2]
    best = None
    for S0 in np.linspace(0.5, 12, 24):
        x, info, ier, _ = fsolve(denk, [S0, 2.0], full_output=True)
        if ier == 1 and max(abs(np.array(denk(x)))) < 1e-9 and x[1] > -2:
            S, d = x; ap, am = (S + d)/2, (S - d)/2
            Dp, Dm = ap + 1, am - 1; Gp, Gm = mu*Dp**2, mu*Dm**2
            r = dict(q=S/2, g=d/2, ap=ap, am=am, oran=(Dm/Dp)**2, Gp=Gp, Gm=Gm,
                     C=ap**2 - Gp*(1 + h*Gp), fout=1/l2 - (ap**2 - Gp*(1 + h*Gp)), fin=fin)
            if best is None or abs(r['q'] - q0) < abs(best['q'] - q0): best = r
    return best

OUT = {}
def fiziksel(r): return r is not None and r['am'] > 0 and r['ap'] > 0     # donma: iki brane de genisler
print('A) 5B rapidite korunumu: KMA penceresi ve esneklik g (fiziksel dal, a-\' > 0)')
for h in (1e-3, 0.01, 0.05, 0.1, 0.2):
    rows = []
    for mu in np.linspace(0.05, 0.6, 221):
        r = kur(mu, h)
        if fiziksel(r): rows.append((mu, r))
    ok = [(m, r) for m, r in rows if r['oran'] < 0.045]
    if not ok:
        print(f'   h={h:6}: KMA ile uyumlu fiziksel cozum yok'); OUT.setdefault('pencere', []).append(dict(h=h)); continue
    mus = [m for m, _ in ok]; gs = [r['g'] for _, r in ok]; qs = [r['q'] for _, r in ok]
    mn = min(ok, key=lambda x: x[1]['oran'])
    rec = dict(h=h, mu_min=min(mus), mu_max=max(mus), g_min=min(gs), g_max=max(gs), q_min=min(qs), q_max=max(qs),
               oran_min=mn[1]['oran'], C_oran=mn[1]['C'])
    OUT.setdefault('pencere', []).append(rec)
    print(f'   h={h:6}: mu=[{rec["mu_min"]:.3f},{rec["mu_max"]:.3f}]  g=[{rec["g_min"]:.3f},{rec["g_max"]:.3f}]  q=[{rec["q_min"]:.2f},{rec["q_max"]:.2f}]'
          f'  en kucuk N-/N+={rec["oran_min"]:.1e}  C\'/C={rec["C_oran"]:.2f}')

print('\nB) Yon taramasi (5B kurali, fiziksel dal):')
say = ters = 0; gmin, gmax = 9, -9; tum = 0
for h in (1e-3, 0.01, 0.05, 0.1, 0.2):
    for mu in np.linspace(0.05, 0.6, 45):
        r = kur(mu, h)
        if r: tum += 1
        if fiziksel(r):
            say += 1; ters += r['oran'] >= 1; gmin = min(gmin, r['g']); gmax = max(gmax, r['g'])
print(f'   {tum} cozumden {say} fiziksel; pozitif brane kaybettigi: {ters};  g araligi [{gmin:.3f}, {gmax:.3f}]')
OUT['yon'] = dict(say=say, ters=int(ters), g_min=gmin, g_max=gmax)

print('\nC) Ufuk kosulu: bulk kara delik ufku branelerin disinda kalmali')
print('   carpisma oncesi f(1) > 0  ->  h < 1/4  (c l < 1: carpisma AdS olcegine gore yavas olmali)')
print('   negatif brane geriye dogru ufka yaklasir: r_h = (M l^2)^(1/4) = (4h)^(1/4)  <- 4B moduli tekilligi a- -> 0')
for h in (0.01, 0.1, 0.2):
    print(f'      h={h}: ufuk r_h = {(4*h)**0.25:.3f}  (carpisma r = 1)')

print('\nD) Bulk yorungeleri (h=0.05, ayna bos cozum) -> bulk_yorunge.json')
h = 0.05; l2 = 4*h
rr = [kur(m, h) for m in np.linspace(0.05, 0.6, 221)]
e = min([r for r in rr if fiziksel(r)], key=lambda r: r['oran'])
OUT['ornek'] = dict(h=h, **e)
print('   ornek:', {k: round(v, 4) for k, v in e.items()})
def yor(sg, tau_end):
    M = 1.0 if tau_end < 0 else e['C']
    G = 0.0 if tau_end < 0 else (e['Gp'] if sg > 0 else e['Gm'])
    def ad(a):
        if tau_end < 0: return -sg*1.0
        return np.sqrt(max(M + (G*(1 + h*G/a**4) if sg > 0 else -G*(1 - h*G/a**4)), 0))
    def rhs(tau, y):
        a, t = y; ap = ad(a); f = a*a/l2 - M/a**2
        return [ap, a*np.sqrt(f + (ap/a)**2)/f]
    s = solve_ivp(rhs, [0, tau_end], [1.0, 0.0], max_step=abs(tau_end)/400, rtol=1e-9,
                  events=lambda tau, y: y[0]*y[0]/l2 - M/y[0]**2 - 1e-3)
    return s.y[0].tolist(), s.y[1].tolist()
Y = {}
for sg, ad_ in ((+1, 'pozitif'), (-1, 'negatif')):
    Y[ad_] = dict(once=yor(sg, -0.6), sonra=yor(sg, 1.0))
json.dump(Y, open('bulk_yorunge.json', 'w'))
json.dump(OUT, open('bulk.json', 'w'), indent=1)
print('   tamam')
