"""H35 sinamasi 3: bukalemun perdelemesi ve Damour-Nordtvedt (Kanno-Soda) cekicisi.
Pozitif branede radyonun maddeye baglasimi alpha = dlnA/dpsi;  Brans-Dicke ile tutarli: alpha^2 = 1/(2 omega_+ + 3) = w^2/3,
w = tanh(psi/sqrt6).  alpha -> 0 iken (w -> 0, sonsuz ayrilik) genel goreliliğe donulur.
(A) Bukalemun/ince kabuk: karanlik enerji olcekli potansiyelle alanin yogun ortamdaki etkin kutlesi m^2 ~ alpha' rho ~ rho/6 (8 pi G=1):
    Compton boyu ~ c / sqrt(G rho) ~ dinamik uzunluk >> nesne boyu  ->  ince kabuk olusmaz.
(B) Cekici: V = Lambda sabit; madde ve isinim ile psi(N), carpisma sonrasi w_f'den baslayarak bugune; BBN, yeniden birlesme ve bugun w ve G.
Cikti: test3.json"""
import json, numpy as np
from scipy.integrate import solve_ivp
out = {}
H0yr = 0.675/9.778e9
# ---------------- (A) ----------------
print('(A) Ince kabuk: Compton boyu / nesne boyu  (m_eff^2 ~ 4 pi G rho alpha-egimi ~ G rho)')
c = 2.998e10; G = 6.674e-8
nes = {'Gunes (ort. yogunluk 1.41 g/cm3)': (1.41, 6.96e10), 'Dunya (5.5)': (5.5, 6.37e8),
       'Gunes Sistemi gezegenler arasi (1e-23)': (1e-23, 1.5e15), 'Samanyolu diski (7e-24)': (7e-24, 3e22)}
A = []
for ad, (rho, R) in nes.items():
    lam = c/np.sqrt(4*np.pi*G*rho/6)
    A.append(dict(nesne=ad, compton_cm=lam, boy_cm=R, oran=lam/R))
    print(f'   {ad:40s}: Compton ~ {lam:.2e} cm, boy {R:.1e} cm, oran {lam/R:.1e}')
print('   -> oran >> 1 her olcekte: karanlik enerji olcekli bir potansiyelle ince kabuk perdelemesi olusmaz;')
print('      Brax ve ark. gibi cok dik potansiyel (ince ayar) gerekir.')
out['ince_kabuk'] = A

# ---------------- (B) ----------------
Om, Or, OL = 0.31, 9.1e-5, 0.69
alpha = lambda p: np.tanh(p/np.sqrt(6))/np.sqrt(3)
def rhs(N, y):
    p, dp = y
    rm, rr = 3*Om*np.exp(-3*N), 3*Or*np.exp(-4*N); rl = 3*OL
    H2 = (rm + rr + rl)/(3 - dp**2/2)
    eps = (rm + 4/3*rr + H2*dp**2)/(2*H2)
    return [dp, -(3 - eps)*dp - rm/H2*alpha(p)]
print('\n(B) Damour-Nordtvedt cekicisi: V = Lambda, psi(N) carpisma sonrasindan (a=1e-12) bugune')
B = []
for q in (1.44, 1.56, 2.0, 2.77):
    wf = (q - 1)/(q + 1); p0 = np.sqrt(6)*np.arctanh(wf)
    s = solve_ivp(rhs, [np.log(1e-12), 0], [p0, 0.0], rtol=1e-10, atol=1e-13, dense_output=True)
    def W(a): return np.tanh(s.sol(np.log(a))[0]/np.sqrt(6))
    def GN(a): w = W(a); return (1 + w**2/3)/(1 - w**2)
    wb, wr, w0 = W(1e-10), W(1/1100), W(1.0)
    p, dp = s.sol(0.0)
    gdot = 2*w0*abs(dp)/np.sqrt(6)*H0yr; gam = -w0**2*2/3
    rec = dict(q=q, w_f=wf, w_BBN=wb, w_rek=wr, w_bugun=w0, G_BBN_bugun=GN(1e-10)/GN(1.0) - 1, G_rek_bugun=GN(1/1100)/GN(1.0) - 1,
               Gdot_G=-gdot, gamma_1=gam, kinetik_max=float(np.max(s.sol(np.linspace(np.log(1e-12), 0, 2000))[1]**2/6)))
    B.append(rec)
    print(f'   q={q}: w_f={wf:.3f} -> w(BBN)={wb:.3f}, w(rek)={wr:.3f}, w(bugun)={w0:.4f};  G_BBN/G_0-1={rec["G_BBN_bugun"]:+.3f}, '
          f'G_rek/G_0-1={rec["G_rek_bugun"]:+.3f};  Gdot/G={-gdot:.1e}/yil, gamma-1={gam:.1e}')
out['cekici'] = B
# bugun Cassini'yi saglayan icin evrim tablosu
zs = [1e4, 3400, 1100, 100, 10, 3, 1, 0]
s = solve_ivp(rhs, [np.log(1e-12), 0], [np.sqrt(6)*np.arctanh(0.2), 0.0], rtol=1e-10, atol=1e-13, dense_output=True)
ev = [dict(z=z, w=float(np.tanh(s.sol(-np.log(1 + z))[0]/np.sqrt(6)))) for z in zs]
print('   q=1.5 (w_f=0.2) evrimi: ' + ', '.join(f'z={e["z"]:g}: w={e["w"]:.4f}' for e in ev))
out['evrim_q15'] = ev
json.dump(out, open('test3.json', 'w'), indent=1)

print('\n(C) Genisleme icin G (tensor, G(+) = G/(1-w^2)) ve kinetik enerji payi; Makale 24 BBN %95: G_BBN/G-1 in [-0.084, +0.054]')
C = []
for r in B:
    gb = 1/(1 - r['w_BBN']**2) - 1; gr = 1/(1 - r['w_rek']**2) - 1
    C.append(dict(q=r['q'], G_BBN=gb, G_rek=gr, kinetik_max=r['kinetik_max'], BBN_uyumlu=bool(gb < 0.054)))
    print(f'   q={r["q"]}: G_BBN/G_0-1 = {gb:+.3f} ({"uyumlu" if gb < 0.054 else "DISLANDI"}),  G_rek/G_0-1 = {gr:+.3f},  en buyuk kinetik pay {r["kinetik_max"]:.1e}')
from scipy.optimize import brentq
wmax = brentq(lambda w: 1/(1 - w**2) - 1 - 0.054, 0.01, 0.9); qmax = (1 + wmax)/(1 - wmax)
print(f'   BBN siniri -> w_f < {wmax:.3f}, q < {qmax:.3f};  H31 penceresiyle: q in [1.44, {qmax:.2f}]')
out['genisleme_G'] = C; out['q_max_BBN'] = qmax
json.dump(out, open('test3.json', 'w'), indent=1)
