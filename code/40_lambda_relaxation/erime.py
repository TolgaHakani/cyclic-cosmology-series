"""Makale 40 / Paper 40 - Steinhardt-Turok gevsemesinde bariyer erimesi (H31: gizli sektor bizim branede).
V = -M^4 chi(T_h) cos(phi/f) + eps phi/(2 pi f),  eps = beta M^4.  Minimumlar ancak M^4 chi > eps/(2 pi) iken var:
chi = (M/T_h)^n  ->  T* = M (2 pi/beta)^(1/n).  T_h > T* iken alan egimde yuvarlanir; T_h < T* olunca en yakin minimumda tuzaklanir (m >> H).
Yuvarlanma: theta'' + (3-eH) theta' = -eps/(2 pi f^2 H^2), theta = phi/f, LCDM arka plani, z = 1e5'ten durgun baslangic.
n: saf SU(2) 22/3-4 = 10/3, saf SU(3) 11-4 = 7, QCD benzeri 8 (seyreltik instanton gazi: b0 - 4).
T_h/T_gamma: carpismada iz anomalisi payi (b alpha_h/4pi)^2, sonra SM entropi aktarimi (3.91/106.75)^(1/3)."""
import numpy as np, json
from scipy.integrate import solve_ivp
H0 = 1.44e-33; Om, Or = 0.31, 9.1e-5; T0 = 2.35e-4        # eV
rhoL = (2.25e-3)**4
def roll(r, fGeV, n, beta=0.1, epsfac=2.0, zi=1e5):
    eps = epsfac*rhoL; M = (eps/beta)**0.25; f = fGeV*1e9
    Ts = M*(2*np.pi/beta)**(1/n); zs = Ts/(r*T0) - 1
    if zs >= zi: return 0.0, M, zs
    zs = max(zs, 0.0)
    def rhs(N, y):
        a = np.exp(N); E2 = Om/a**3 + Or/a**4 + 0.69; eH = (1.5*Om/a**3 + 2*Or/a**4)/E2
        return [y[1], -(3 - eH)*y[1] - eps/(2*np.pi*f**2*H0**2*E2)]
    s = solve_ivp(rhs, [np.log(1/(1+zi)), np.log(1/(1+zs))], [0.0, 0.0], rtol=1e-10, atol=1e-14)
    return -s.y[0, -1]/(2*np.pi), M, zs
if __name__ == '__main__':
    OUT = {}
    print('1) Carpismada gizli sektorun isinmasi (iz anomalisi) ve bugunku foton sicakligina gore oran')
    for N, b in ((2, 22/3), (3, 11.0)):
        frac = (b*(1/75)/(4*np.pi))**2; gh = 2*(N**2 - 1); rc = (frac*106.75/gh)**0.25; rg = rc*(3.91/106.75)**(1/3)
        dNeff = 4.40*(gh/2)*rg**4
        OUT[f'SU{N}'] = dict(uretim_payi=frac, Th_T_carpisma=rc, Th_Tgamma=rg, dNeff=dNeff)
        print(f'   SU({N}): pay {frac:.1e}, T_h/T (carpisma) = {rc:.2f}, T_h/T_gamma = {rg:.3f}, Delta N_eff = {dNeff:.1e}')
    print('\n2) Asilan minimum sayisi (beta=0.1, eps=2 rho_Lambda, M = 4.76 meV)')
    rs = (0.03, 0.06, 0.1, 0.17, 0.3)
    tab = []
    for n, lab in ((10/3, 'saf SU(2)'), (7, 'saf SU(3)'), (8, 'QCD benzeri')):
        for fGeV in (1e14, 1e15, 1e16):
            row = [roll(r, fGeV, n)[0] for r in rs]; tab.append(dict(n=n, f=fGeV, r=list(rs), minimum=row))
            print(f'   n={n:4.2f} ({lab:11s}) f={fGeV:.0e} GeV: ' + '  '.join(f'r={r}: {m:.2g}' for r, m in zip(rs, row)))
    OUT['tablo'] = tab
    print('\n3) Esik: yarim minimumdan az yuvarlanma icin T_h/T_gamma ust siniri')
    esik = []
    for n in (10/3, 7, 8):
        for fGeV in (1e14, 3e14, 1e15, 1e16):
            g = np.geomspace(1e-3, 1, 400); m = np.array([roll(r, fGeV, n)[0] for r in g]); ok = g[m < 0.5]
            e = float(ok.max()) if len(ok) else 0.0; esik.append(dict(n=n, f=fGeV, r_max=e))
            print(f'   n={n:4.2f} f={fGeV:.0e}: T_h/T_gamma < {e:.3f}')
    OUT['esik'] = esik
    print('\n4) Carpisma tekmesi: kuantum tekmeleri dphi ~ H/2pi; bir minimum icin H ~ 2 pi f -> T_carp < sqrt(2 pi f M_P_red)')
    for fGeV in (1e14, 1e15, 1e16):
        Tk = np.sqrt(2*np.pi*fGeV*2.435e18); OUT[f'tekme_{fGeV:.0e}'] = Tk; print(f'   f={fGeV:.0e} GeV: T_carpisma < {Tk:.1e} GeV')
    json.dump(OUT, open('erime.json', 'w'), indent=1)
