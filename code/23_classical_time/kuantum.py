"""Kuantum yönler / quantum aspects:
T1 erken (öngörülemeyen) donma kabarcıkları: hücre başına oran H*exp(-S), S = pi/(H t_P)^2 (Gibbons–Hawking dalgalanması);
   bugünün Hubble hacminden türeyen hücrelerde beklenen kabarcık sayısı N(x), x = H t_P.
T2 bugünkü bastırma exp(-S0) ve Higgs boşluk bozunması ile karşılaştırma.
T3 dönüşte dalga fonksiyonu: genişleyen ve büzülen kolların göreli WKB evresi ~ S_hücre -> girişim/eşevrelilik ölçütü.
T4 yeniden titreşim: donmuş tensör modlarının genliği P_h = (2/pi^2)(H/Mbar)^2 = (16/pi)(H t_P)^2 ve eğim n_t = -2e/(1-e), e = (3/2)(1+w)."""
import numpy as np, json
from scipy.integrate import quad
from scipy.optimize import brentq
TP = 5.391247e-44; H0 = 67.5 / 3.0856776e19; ODE = 0.69
x0 = H0 * np.sqrt(ODE) * TP                     # bugünkü karanlık enerji H'si Planck biriminde
S0 = np.pi / (H0 * TP)**2
def lnN(x, k):
    """ln(beklenen kabarcık sayısı) x'e kadar / up to x; log-uzayda integral."""
    p = 3 * (1 + 2 / k)
    f = lambda u: np.exp(p * (u - np.log(x0)) - np.pi * np.exp(-2 * u) - BIG)
    return f
out = {'S0': S0, 'log10_suppression_today': -S0 / np.log(10), 'rows': []}
for w in (-1.01, -1.02, -1.05, -1.2, -1.5):
    k = 3 * abs(1 + w); p = 3 * (1 + 2 / k)
    # integrandın logaritması g(u) = ln(2/k) + p(u - ln x0) - pi e^{-2u}; N(x) = ∫_{-inf}^{ln x} e^{g} du
    g = lambda u: np.log(2 / k) + p * (u - np.log(x0)) - np.pi * np.exp(-2 * u)
    def logN(lx):
        m = max(g(u) for u in np.linspace(lx - 6, lx, 400))
        val = quad(lambda u: np.exp(g(u) - m), lx - 8, lx, limit=400)[0]
        return m + np.log(val)
    lxs = brentq(lambda lx: logN(lx), np.log(1e-4), 0.0)   # N = 1
    xs = np.exp(lxs)
    lead = 2 / k * (1 / xs - 1)                              # t_P önce, küresel donmadan / before global freezing
    nt = -2 * (1.5 * (1 + w)) / (1 - 1.5 * (1 + w))
    r = dict(w=w, x_star=xs, S_at_star=np.pi / xs**2, lead_tP=lead, n_t=nt, Ph_freeze=16 / np.pi, Ph_star=16 / np.pi * xs**2,
             logN_at_freeze_log10=logN(0.0) / np.log(10))
    out['rows'].append(r)
    print('w=%.2f  first premature bubble at H t_P=%.4f (S=%.0f), %.0f t_P before global freezing; log10 N(x=1)=%.0f; n_t=%.3f'
          % (w, xs, np.pi / xs**2, lead, r['logN_at_freeze_log10'], nt))
print('today S0=%.3e  -> probability per Hubble time per Hubble volume ~ 10^(-%.2e)' % (S0, S0 / np.log(10)))
# T3: WKB evresi / phase: dönüş bölgesinin eylemi ~ ufuk entropisi; eşevrelilik (decoherence) ölçütü |faz| >> 1
for S in (np.pi, 10, 1e3, S0):
    print('S=%.3g  interference visibility ~ exp(-S/pi) ~ %.3g' % (S, np.exp(-S / np.pi)))
out['visibility_pi'] = float(np.exp(-1.0))
json.dump(out, open('kuantum.json', 'w'), indent=1, default=float)
