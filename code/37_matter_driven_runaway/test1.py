"""H35 sinamasi 1: tek potansiyel erken kacis + gec yavas yuvarlanma uretebilir mi?
Kanonik radyon psi = |phi| = sqrt6 |u|,  w = e^{-kL} = tanh(psi/sqrt6).  w -> 0 (sonsuz ayrilik) psi = 0'da: SONLU alan uzakligi.
(a) alan butcesi: w'den sinira kalan mesafe psi_kalan = sqrt6 atanh(w)
(b) carpisma sonrasi H31 degerinden (w_f) Cassini/MESSENGER bolgesine gereken alan yolu
(c) BBN oncesi kacis -> radyon salinim enerjisi (moduli sorunu):  rho_osc/rho_r (H=m) ~ Dpsi^2/6, sonra ~ a ile buyur
(d) BBN sonrasi kacis -> G degisimi w_f^2/(1-w_f^2) ve Gdot/G
(e) 'ozel an' olasiligi: |psi'| hizinda Cassini bolgesinde kalma suresi
Cikti: test1.json"""
import json, numpy as np
H0yr = 0.675/9.778e9
out = {}
psi = lambda w: np.sqrt(6)*np.arctanh(w)
wC, wM = 0.0061, None
print('(a) alan butcesi: Cassini bolgesi w<0.0061 -> psi < %.4f ;  MESSENGER (|phi\'|=0.26) w<0.0027 -> psi < %.4f' % (psi(0.0061), psi(0.0027)))
out['psi_cassini'] = psi(0.0061); out['psi_mes'] = psi(0.0027)
print('    Makale 35 tablosunda varsayilan |phi\'| = 0.10-0.25 ile sinira kalan sure (e-katlanma):')
rows = []
for w in (0.0061, 0.003, 0.0012):
    for v in (0.1, 0.25):
        t = psi(w)/v; rows.append(dict(w=w, v=v, dN_sinira=t, Gyr=t/(H0yr*1e9)))
        print(f'      w={w}, |phi\'|={v}: sinira {t:.3f} e-katlanma (~{t/(H0yr*1e9):.2f} Gyr)')
out['butce'] = rows
vmax = psi(0.0061)/1.0
print(f'    son ~1 e-katlanma (karanlik enerji cagi) boyunca Cassini bolgesinde kalmak icin |phi\'| < {vmax:.4f}'
      f'  ->  1+w < {vmax**2/(3*0.69):.1e}  (pratikte kozmolojik sabit)')
out['v_max_1e'] = vmax; out['1pw_max'] = vmax**2/(3*0.69)

print('\n(b) H31 donma degerinden Cassini bolgesine gereken alan yolu:')
yol = []
for q in (1.44, 2.0, 2.77):
    wf = (q - 1)/(q + 1); d = psi(wf) - psi(0.0061)
    yol.append(dict(q=q, w_f=wf, dpsi=d)); print(f'    q={q}: w_f={wf:.3f}, psi_f={psi(wf):.3f}, gereken yol {d:.3f}')
out['yol'] = yol

print('\n(c) BBN oncesi kacis: H ~ m aninda rho_osc/rho_r ~ Dpsi^2/6, esitlige kadar ~ T_osc/T_esit kat buyur (T_esit=0.8 eV)')
mod = []
for q in (1.44, 2.0):
    d = yol[[r['q'] for r in yol].index(q)]['dpsi']; f0 = d**2/6
    for Tosc in (1e6, 1e9):           # eV: 1 MeV, 1 GeV
        r = f0*Tosc/0.8; mod.append(dict(q=q, T_osc_eV=Tosc, oran_esitlik=r))
        print(f'    q={q}: Dpsi={d:.2f}, baslangic {f0:.3f};  T_osc={Tosc:.0e} eV -> esitlikte rho_osc/rho_r ~ {r:.1e}  (karanlik madde ~1)')
print('    -> radyon hafifse evreni kat kat kapatir; bozunmasi icin m >~ 10-100 TeV gerekir: o zaman agir/kararlidir, karanlik enerji olamaz')
out['moduli'] = mod

print('\n(d) BBN sonrasi kacis: G degisimi ve hizi')
gg = []
for q in (1.44, 1.56, 2.0, 2.77):
    wf = (q - 1)/(q + 1); dG = wf**2/(1 - wf**2)
    for dt in (5.0, 10.0):             # Gyr: kacisin suresi
        gd = dG/(dt*1e9); gg.append(dict(q=q, dG=dG, sure_Gyr=dt, Gdot=gd))
    print(f'    q={q}: Delta G/G = {dG:.3f};  5-10 Gyr icinde olursa |Gdot/G| ~ {dG/5e9:.1e}-{dG/10e9:.1e} /yil  (MESSENGER sinir 4e-14)')
out['bbn_sonrasi'] = gg

print('\n(e) Ozel an: |phi\'| hizinda Cassini bolgesini (psi<0.015) gecis suresi / karanlik enerji cagi (~1 e-katlanma)')
oz = []
for v in (0.05, 0.1, 0.26):
    p = min(1.0, psi(0.0061)/v); oz.append(dict(v=v, olasilik=p)); print(f'    |phi\'|={v}: {100*p:.1f}%')
out['ozel_an'] = oz
json.dump(out, open('test1.json', 'w'), indent=1)
