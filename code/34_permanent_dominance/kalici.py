"""Makale 34 / Paper 34 — Kalici baskinlik / Permanent dominance.
Birimler: carpismada a=1, gelis ayrilma egimi c=1, dusuk enerji (h=0), g=1 (Makale 32-33).
Carpisma sonrasi a+-' = q +- 1, toplam isinim Gam+ + Gam- = 4q, oz-tutarli uretim Gam+- = mu (q+-2)^2, mu = 2q/(q^2+4).
Adim 1: siralama ve gerilim isaretleri korunur; cok dongulu harita (taze uretim + miras + Hawking donusturucusu).
Adim 2: bulk kara deliginin kutlesi M' ve iki braneli 4B kutlecekim ozdesligi.
Adim 3: guncel N_eff (ACT DR6, SPT-3G) ile sinama; Makale 26, 27, 31, 32 sinirlarinin guncellenmesi.
Adim 4: son gecisteki gerilim donusumu (kucuk instanton) testi.
Cikti: kalici.json"""
import json, numpy as np
from scipy.stats import norm
OUT = {}
r_f = lambda q: ((q - 2)/(q + 2))**2          # taze uretimde ayna/gorunur enerji orani (Higgs kanali)
NEFF_K = 6.14                                  # Delta N_eff = 6.14 x^4 (KMA, Makale 26)

# ---------------- Adim 1a: siralama korunur ----------------
print('ADIM 1a: brane siralamasi (a+ > a-) ve bukulme w = a-/a+')
ok = True
for q in np.linspace(1.01, 10, 400):
    for tau in np.linspace(-0.99, 50, 400):
        ap = 1 - tau if tau < 0 else 1 + (q + 1)*tau
        am = 1 + tau if tau < 0 else 1 + (q - 1)*tau
        if not (0 < am < ap or (tau == 0)): ok = False
print(f'   q in (1,10], tau in (-1, 50] (tau=-1: bulk ufku): her yerde 0 < a- < a+  ->  {ok}')
print('   gerilimler brane sabitleri (+sigma, -sigma); siralama korunursa sonraki carpismada da ayni brane pozitif')
OUT['siralama_korunur'] = bool(ok)

# ---------------- Adim 2: bulk kara deligi ----------------
print('\nADIM 2: bulk kutlesi  M\' = (q+1)^2 - Gam+  =  (w^2 Gam+ + Gam-)/(1-w^2)  (her paylasim icin ozdes)')
maxerr = 0
for q in np.linspace(1.01, 10, 300):
    w = (q - 1)/(q + 1)
    for Gm in np.linspace(0, 4*q*0.5, 20):
        Gp = 4*q - Gm
        maxerr = max(maxerr, abs(((q + 1)**2 - Gp) - (w**2*Gp + Gm)/(1 - w**2)))
print(f'   en buyuk sapma: {maxerr:.1e}')
print('   sonuc: H+^2 a^4 = (Gam+ + Gam-)/(1-w^2): iki branenin isinimi ayni G4 = G/(1-w^2) ile kutlecekir;')
print('   bulk kara deligi ayri bir karanlik isinim turu DEGIL (Delta N_eff katkisi yok).')
tab2 = []
for q in (1.5, 2.0, 2.5):
    mu = 2*q/(q**2 + 4); Gp, Gm = mu*(q + 2)**2, mu*(q - 2)**2; w = (q - 1)/(q + 1)
    tab2.append(dict(q=q, w=w, M_oran=((q + 1)**2 - Gp)/Gp, G4_oran=1/(1 - w**2), ayna=Gm/Gp))
    print(f'   q={q}: M\'/Gam+ = {tab2[-1]["M_oran"]:.4f},  G4/G = {1/(1-w**2):.4f},  ayna Gam-/Gam+ = {Gm/Gp:.4f}')
print('   Not: radyon BBN sonrasi kayarsa G4 degisir; Makale 24 (|dG/G|<~0.05) -> |d(w^2)| < 0.05 (1-w^2)')
OUT['adim2'] = dict(maks_sapma=maxerr, tablo=tab2)

# ---------------- Adim 3: guncel N_eff ----------------
print('\nADIM 3: guncel N_eff (Delta N_eff >= 0 fiziksel onsel, %95 tek yanli ust sinir)')
veri = {'P-ACT-LB (ACT DR6)': (2.86, 0.13), 'P-ACT-LB-BBN': (2.89, 0.11), 'CMB-SPA (SPT-3G dahil)': (2.81, 0.12)}
sin = {}
for ad, (m, s) in veri.items():
    mu0 = m - 3.044
    t0 = 1 - norm.cdf((0 - mu0)/s)                          # P(dN >= 0)
    U = mu0 + s*norm.ppf(norm.cdf(-mu0/s) + 0.95*t0)        # Bayes, kesik onsel
    Uf = max(mu0 + 1.645*s, 0)                              # basit tek yanli (frekansci)
    sin[ad] = dict(merkez=mu0, bayes95=U, frek95=Uf)
    print(f'   {ad:26s}: Delta N_eff = {mu0:+.3f} +- {s}  ->  %95 ust sinir: Bayes {U:.3f}, basit {Uf:.3f}')
U = max(v['bayes95'] for v in sin.values())                 # en temkinli
rmax = U/NEFF_K; xmax = rmax**0.25
g = np.linspace(1.0001, 10, 200000); ok = r_f(g) < rmax
qlo, qhi = g[ok].min(), g[ok].max()
print(f'   temkinli sinir Delta N_eff < {U:.3f}  ->  N-/N+ < {rmax:.4f},  x = T_ayna/T < {xmax:.3f}  (eski: 0.045, 0.46)')
print(f'   H31 Higgs kanali penceresi (yalniz taze uretim): q in [{qlo:.2f}, {qhi:.2f}]   (eski: [1.30, 3.08])')
print('   Makale 32 kanallari: Higgs 0.07-0.13 (q=1.5-2.5) UYUMLU; fermiyon/konformal 0.2-2 cogunlukla DISLANDI')
OUT['adim3'] = dict(veri=sin, dNeff_max=U, rmax=rmax, xmax=xmax, q_pencere=[qlo, qhi])

# ---------------- Adim 1b: cok dongulu harita ----------------
# yeni evrenin isinimi: phi kesri miras (onceki evrenin kazanan sektorune ait, Hawking 'kazanan hepsini alir'),
# 1-phi kesri taze carpisma uretimi (N+:N- = 1:r_f, her zaman pozitif brane lehine)
def adim(r, rf, phi):
    if r < 1:   m, v = (1 - phi)*rf/(1 + rf), phi + (1 - phi)/(1 + rf)     # gorunur kazanmisti
    else:       m, v = phi + (1 - phi)*rf/(1 + rf), (1 - phi)/(1 + rf)     # ayna kazanmisti
    return m/v
print('\nADIM 1b: cok dongulu harita  r_{n+1} = F(r_n; r_f, phi)')
print('   sabit nokta (gorunur baskin): r* = (1-phi) r_f / (1 + phi r_f)  < r_f   (miras aynayi daha da sogutur)')
print('   ayna baskinliginin devrilme kosulu: 2 phi + r_f < 1  ->  phi < (1-r_f)/2')
traj = {}
for phi in (0.0, 0.2, 0.45, 0.6, 0.9):
    r = 5.0; seq = [r]
    for n in range(12): r = adim(r, r_f(2.3), phi); seq.append(r)
    traj[str(phi)] = seq
    print(f'   phi={phi}: ayna sicak basladi (r0=5) -> r_12 = {seq[-1]:.4g}  {"(pozitif brane devraldi)" if seq[-1] < 1 else "(ayna baskinligi surdu)"}')
OUT['yorunge'] = traj

print('\n   gurultu: her dongude q log-duzgun [1.05, 10], 10^5 dongu, gorunur baslangic')
rng = np.random.default_rng(7); MC = {}
for phi in (0.0, 0.5, 0.9):
    r = 0.01; rs = []; flip = 0
    qs = 10**rng.uniform(np.log10(1.05), 1, 100000)
    for qq in qs:
        r = adim(r, r_f(qq), phi); rs.append(r); flip += r >= 1
    rs = np.array(rs); frac = np.mean(NEFF_K*rs < U)
    MC[str(phi)] = dict(donusum=int(flip), ort_dNeff=float(NEFF_K*rs.mean()), act_uyumlu=float(frac),
                        yuzdelik=np.percentile(NEFF_K*rs, [5, 50, 95]).tolist())
    print(f'   phi={phi}: sektor donusumu = {flip},  ortalama Delta N_eff = {NEFF_K*rs.mean():.3f},'
          f'  ACT ile uyumlu dongu orani = {100*frac:.0f}%,  Delta N_eff 5-50-95% = {np.round(NEFF_K*np.percentile(rs,[5,50,95]),3)}')
OUT['monte_carlo'] = MC

# ---------------- Adim 4: son gecisteki donusum testi ----------------
print('\nADIM 4: son gecis aninda gerilimler donmus olsaydi (kucuk instanton): onceki evrende ayna sicak (r_{n-1}>1)')
res4 = []
for phi in (0.0, 0.005, 0.01, 0.02, 0.05, 0.1, 0.3):
    best = min(adim(5.0, r_f(qq), phi) for qq in np.linspace(1.05, 10, 2000))
    res4.append(dict(phi=phi, r_min=best, dNeff_min=NEFF_K*best, act=bool(NEFF_K*best < U)))
    print(f'   phi={phi:5}: bugun en az Delta N_eff = {NEFF_K*best:.3g}  ->  ACT ile {"UYUMLU" if NEFF_K*best < U else "DISLANDI"}')
phis = np.linspace(0, 0.2, 20001)
phicrit = max(p for p in phis if min(adim(5.0, r_f(2.0), p), 1e9)*NEFF_K < U)
print(f'   kritik miras kesri: phi > {phicrit:.4f} ise son gecisteki donusum ACT ile dislanir')
OUT['adim4'] = dict(tablo=res4, phi_kritik=phicrit)
json.dump(OUT, open('kalici.json', 'w'), indent=1)
