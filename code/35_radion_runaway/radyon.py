"""Makale 35 / Paper 35 — Radyon runaway hipotezi / the radion-runaway hypothesis.
Hipotez: karanlik enerji, braneler arasi mesafenin (radyonun) potansiyel enerjisidir; potansiyeldeki periyodik
modulasyon log-periyodik w(z)'yi uretir ve radyon donmus degerinden (carpisma sonrasi w_f=(q-1)/(q+1)) kacar.
Birimler: 8 pi G = 1, H0 = 1. Pozitif branede G4 = G/(1-w^2), w = e^{-kL} = tanh|u|, u = phi/sqrt6 (Makale 33-34).
A) mekanizma: V = V0 e^{-lam phi} [1 + A cos(phi/f)] ile w(z) ve log-periyodik uyum; omega ~ <phi'>/(2f)
B) Cassini: omega_BD = 1.5 (w^-2 - 1) > 4e4  (Garriga-Tanaka, pozitif brane)
C) Ay lazer: |dlnG/dt| = 2 w |phi'| H0 / sqrt6 < 2.2e-13 /yil  (Hofmann-Muller 2018, ~%95)
D) BBN->bugun: Delta[w^2/(1-w^2)] < 0.05 (Makale 24)
Cikti: radyon.json"""
import json, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, curve_fit
OUT = {}
H0yr = 0.675/9.778e9            # H0 [1/yil], h = 0.675
GDOT = 2.2e-13; GMES = 4.0e-14; OMBD = 4.0e4   # Ay lazer (~%95), MESSENGER |Gdot/G| < 4e-14 (Genova+2018)

# ---------------- B, C, D: kisitlar ----------------
print('B) Cassini: w = e^-kL icin omega_BD = 1.5 (1/w^2 - 1) > 4e4')
w_cas = 1/np.sqrt(OMBD/1.5 + 1); print(f'   w < {w_cas:.4f}  ->  kL > {-np.log(w_cas):.2f}')
qs = np.array([1.44, 2.0, 2.77]); wf = (qs - 1)/(qs + 1)
for q, w in zip(qs, wf):
    print(f'   H31 donma degeri q={q}: w_f={w:.3f}, omega_BD={1.5*(1/w**2-1):.1f}  (Cassini {OMBD:.0f}) -> {"IHLAL" if 1.5*(1/w**2-1) < OMBD else "uyumlu"}')
OUT['cassini'] = dict(w_max=w_cas, kL_min=-np.log(w_cas), H31_omegaBD=[1.5*(1/w**2-1) for w in wf])
print('   -> hafif (kararli kilinmamis) radyon, H31 donma degerinde Cassini tarafindan ~1000 kat dislanir;')
print('      ya radyon agirdir (karanlik enerji olamaz) ya da braneler o zamandan beri ayrilmistir (runaway): kL_bugun > 5.1')

print('\nD) BBN->bugun G degisimi tamamen BBN sonrasi kacistan geliyorsa:')
wb = np.sqrt(0.05/1.05); qb = (1 + wb)/(1 - wb)
print(f'   w_BBN < {wb:.3f}  ->  q < {qb:.3f};  H31 penceresiyle kesisim q in [1.44, {qb:.2f}]'
      f'  (log-duzgun [1,10] onselle olasilik {np.log10(qb/1.44):.3f})')
print('   aksi halde kacisin buyuk kismi BBN oncesinde olmalidir')
OUT['bbn'] = dict(w_max=wb, q_max=qb, P_pencere=np.log10(qb/1.44))

print('\nC) Ay lazer: bugunku yuvarlanma hizi |dphi/dN| < GDOT sqrt6 / (2 w H0)')
rows = []
for wn in (w_cas, 3e-3, 1e-3, 3e-4):
    vmax = GDOT*np.sqrt(6)/(2*wn*H0yr); emax = 2*vmax**2/(3*0.69)
    rows.append(dict(w=wn, kL=-np.log(wn), v_max=vmax, eps_max=emax))
    print(f'   w_bugun={wn:.4g} (kL={-np.log(wn):.2f}): |dphi/dN| < {vmax:.3f},  1+<w> < {vmax**2/(3*0.69):.3g},  eps < {emax:.3g}')
OUT['ay_lazer'] = rows
print('   MESSENGER (gezegen dinamigi): |Gdot/G| < 4e-14 /yil  ->  w |phi\'| < GMES sqrt6/(2 H0)')
wv_max = GMES*np.sqrt(6)/(2*H0yr); print(f'   w |phi\'| < {wv_max:.2e}')
for v in (0.1, 0.26, 0.5):
    print(f'      |phi\'|={v}: w < {wv_max/v:.4f}  (kL > {-np.log(wv_max/v):.2f})')
OUT['messenger'] = dict(wv_max=wv_max, w_max={str(v): wv_max/v for v in (0.1, 0.26, 0.5)})

# ---------------- A: mekanizma ----------------
Om0, Or0 = 0.31, 9.1e-5
def koş(V0, lam, A, f, delta=0.0, N0=-8.0):
    V = lambda p: V0*np.exp(-lam*p)*(1 + A*np.cos(p/f + delta))
    dV = lambda p: V0*np.exp(-lam*p)*(-lam*(1 + A*np.cos(p/f + delta)) - A/f*np.sin(p/f + delta))
    def rhs(N, y):
        p, dp = y
        rm, rr = 3*Om0*np.exp(-3*N), 3*Or0*np.exp(-4*N)
        H2 = (rm + rr + V(p))/(3 - dp**2/2)
        eps = (rm + 4/3*rr + H2*dp**2)/(2*H2)
        return [dp, -(3 - eps)*dp - dV(p)/H2]
    s = solve_ivp(rhs, [N0, 0], [0.0, 0.0], rtol=1e-9, atol=1e-12, dense_output=True, max_step=0.01)
    return s, V
def H2_0(V0, *a):
    s, V = koş(V0, *a); p, dp = s.y[:, -1]
    return (3*Om0 + 3*Or0 + V(p))/(3 - dp**2/2)
def model(lam, A, f, delta=0.0):
    V0 = brentq(lambda v: H2_0(v, lam, A, f, delta) - 1, 0.5, 20)
    s, V = koş(V0, lam, A, f, delta)
    N = np.linspace(np.log(1/4), 0, 400); p, dp = s.sol(N)
    rm, rr = 3*Om0*np.exp(-3*N), 3*Or0*np.exp(-4*N)
    H2 = (rm + rr + V(p))/(3 - dp**2/2); K = H2*dp**2/2
    w = (K - V(p))/(K + V(p))
    return N, w, dp, V0
from scipy.signal import find_peaks
def model_uzun(lam, A, f, delta=0.0, zmax=6.0):
    V0 = brentq(lambda v: H2_0(v, lam, A, f, delta) - 1, 0.3, 30)
    s, V = koş(V0, lam, A, f, delta)
    N = np.linspace(-np.log(1 + zmax), 0, 6000); p, dp = s.sol(N)
    rm, rr = 3*Om0*np.exp(-3*N), 3*Or0*np.exp(-4*N)
    H2 = (rm + rr + V(p))/(3 - dp**2/2); K = H2*dp**2/2
    return N, (K - V(p))/(K + V(p)), p, dp, V0
print('\nA) Mekanizma: V = V0 e^{-lam phi}[1 + A cos(phi/f)], 1+w tepeleri arasindaki alan farki 2 pi f mi?')
mech = []
print('   (i) hapsolma rejimi A/f > lam(1-A): yerel cukurlar -> alan hapsolur, hizli titresir, w ~ -1 (kacis yok)')
for lam, A, f in ((1.2, 0.3, 0.02),):
    Ntr, wtr, ptr, dptr, _ = model_uzun(lam, A, f)
    OUT['hapsolma'] = dict(lam=lam, A=A, f=f, w0=float(wtr[-1]), dphi_toplam=float(abs(ptr[-1]-ptr[0])))
    print(f'      lam={lam} A={A} f={f}: w0={wtr[-1]:.4f}, z<6 boyunca toplam alan yer degistirmesi {abs(ptr[-1]-ptr[0]):.4f}')
print('   (ii) tekduze rejim A/f < lam(1-A): A = 0.6 lam f')
for lam, f in ((1.2, 0.015), (2.0, 0.015), (0.5, 0.012), (0.5, 0.02)):
    A = 0.6*lam*f
    N, w, p, dp, V0 = model_uzun(lam, A, f)
    pk, _ = find_peaks(1 + w, prominence=1e-4)
    if len(pk) < 2: print(f'   lam={lam} A={A} f={f}: yeterli tepe yok'); continue
    dphi = np.abs(np.diff(p[pk]))/(2*np.pi*f); dN = np.diff(N[pk])
    zc = np.exp(-0.5*(N[pk][1:] + N[pk][:-1])) - 1
    om_loc = np.pi/dN; om_pr = np.abs(np.array([np.mean(dp[pk[i]:pk[i+1]]) for i in range(len(pk)-1)]))/(2*f)
    rec = dict(lam=lam, A=A, f=f, V0=V0, w0=float(w[-1]), v0=float(abs(dp[-1])), n_tepe=int(len(pk)), dphi_2pif=dphi.tolist(), z=zc.tolist(),
               omega_yerel=om_loc.tolist(), omega_ongoru=om_pr.tolist())
    mech.append(rec)
    print(f'   lam={lam} A={A:.4f} f={f}: w0={w[-1]:.3f}, |phi\'(0)|={abs(dp[-1]):.3f}, {len(pk)} tepe (z<6);  tepeler arasi dphi/(2 pi f) = {np.round(dphi,3)}')
    print(f'      yerel omega (z={np.round(zc,2)}): {np.round(om_loc,2)}  ongoru <|phi\'|>/2f: {np.round(om_pr,2)}')
OUT['mekanizma'] = mech
N, w, p, dp, V0 = model_uzun(0.5, 0.6*0.5*0.012, 0.012)
OUT['ornek_egri'] = dict(z=(np.exp(-N) - 1)[::10].tolist(), w=w[::10].tolist())
json.dump(OUT, open('radyon.json', 'w'), indent=1)

# ---------------- E: ortak ongoru (G-dot ve gamma) ----------------
print('\nE) Ongoru: kacis surerken G4 = G/(1-w^2) azalir; Gdot/G = -2 w |phi\'| H0/sqrt6,  gamma-1 = -1/(omega_BD+2)')
E = []
for wn in (0.006, 0.003, 0.0012):
    for v in (0.1, 0.25):
        gd = -2*wn*v*H0yr/np.sqrt(6); om = 1.5*(1/wn**2 - 1); gm = -1/(om + 2)
        E.append(dict(w=wn, v=v, Gdot_G=gd, gamma_1=gm))
        print(f'   w={wn}, |phi\'|={v}: Gdot/G = {gd:.2e} /yil,  gamma-1 = {gm:.2e}')
print('   olcumler: Ay lazer Gdot/G = (7.1 +- 7.6)e-14; MESSENGER |Gdot/G| < 4e-14 /yil; Cassini gamma-1 = (2.1 +- 2.3)e-5')
for e in E: e['MESSENGER_uyumlu'] = bool(abs(e['Gdot_G']) < GMES)
OUT['ongoru'] = E
# carpisma sonrasi kacis icin gereken alan yer degistirmesi
dq = []
for q in (1.44, 2.0, 2.77):
    wf = (q - 1)/(q + 1); du = np.arctanh(wf) - np.arctanh(0.0061)
    dq.append(dict(q=q, w_f=wf, dphi=np.sqrt(6)*du, dkL=np.log(wf/0.0061)))
    print(f'   q={q}: w_f={wf:.3f} -> w<0.0061 icin Delta(kL) = {np.log(wf/0.0061):.2f}, Delta phi = {np.sqrt(6)*du:.2f} (Planck)')
OUT['kacis_mesafesi'] = dq
json.dump(OUT, open('radyon.json', 'w'), indent=1)
