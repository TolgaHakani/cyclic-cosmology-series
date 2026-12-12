"""
Ön veri analizi: DESI DR2 BAO + BBN + CMB theta_* (arka plan düzeyi)
Preliminary data analysis: DESI DR2 BAO + BBN + CMB theta_* (background level)

Modeller / Models:
  LCDM        : w = -1                                   (3 kozmolojik parametre)
  CPL         : w = w0 + wa (1 - a)                      (+2)
  Log-periyodik: w = -1 + eps sin^2(omega ln a + phi)    (+3)

Veri / Data:
  DESI DR2 BAO, Table 4 of arXiv:2503.14738 (DESI Collaboration 2025)
  BBN:  omega_b = 0.02218 +/- 0.00055        (DESI DR2, Eq. 14)
  CMB:  100 theta_* = 1.04110 +/- 0.00053    (DESI DR2, Eq. 16)

Yaklaşımlar / Approximations:
  - r_d ve r_s(z*) sayısal integral; z_d (Eisenstein & Hu 1998) ve z* (Hu & Sugiyama 1996)
    uydurma formülleri. Her ikisi Planck 2018 referans değerlerine kalibre edilir:
    r_d(ref) = 147.05 Mpc (DESI DR2 Eq. 2), 100 theta_*(ref) = 1.04110.
  - Nötrinolar kütlesiz ışınım olarak alınır (N_eff = 3.044).
  - Tam olabilirlik (likelihood) değil; Gauss chi^2 ve en iyi uyum. MCMC yapılmamıştır.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize

C = 299792.458  # km/s
OMG_GAMMA = 2.4728e-5            # omega_gamma (T_CMB = 2.7255 K)
NEFF = 3.044
OMG_R = OMG_GAMMA * (1 + 0.2271 * NEFF)

# ---------------- DESI DR2 BAO (arXiv:2503.14738, Table 4) ----------------
BGS = (0.295, 7.942, 0.075)   # z, D_V/r_d, sigma
ANI = [  # z, DM/rd, sDM, DH/rd, sDH, r
    (0.510, 13.588, 0.167, 21.863, 0.425, -0.459),
    (0.706, 17.351, 0.177, 19.455, 0.330, -0.404),
    (0.934, 21.576, 0.152, 17.641, 0.193, -0.416),
    (1.321, 27.601, 0.318, 14.176, 0.221, -0.434),
    (1.484, 30.512, 0.760, 12.817, 0.516, -0.500),
    (2.330, 38.988, 0.531, 8.632, 0.101, -0.431),
]
N_DATA = 1 + 2 * len(ANI) + 2   # BAO + BBN + theta_*  = 15
OMB_BBN, S_OMB = 0.02218, 0.00055
THETA, S_THETA = 1.04110, 0.00053


# ---------------- Karanlık enerji / dark energy ----------------
def f_de(a, model, p):
    if model == "lcdm":
        return np.ones_like(a)
    if model == "cpl":
        w0, wa = p
        return a ** (-3 * (1 + w0 + wa)) * np.exp(-3 * wa * (1 - a))
    if model == "log":
        eps, om, ph = p
        return a ** (-1.5 * eps) * np.exp(
            3 * eps / (4 * om) * (np.sin(2 * om * np.log(a) + 2 * ph) - np.sin(2 * ph)))
    raise ValueError(model)


def E(z, h, omb, omc, model, p):
    a = 1.0 / (1.0 + z)
    om_m = (omb + omc) / h**2
    om_r = OMG_R / h**2
    om_de = 1 - om_m - om_r
    return np.sqrt(om_m * a**-3 + om_r * a**-4 + om_de * f_de(a, model, p))


def DM(z, *args):
    return C / (100 * args[0]) * quad(lambda x: 1 / E(x, *args), 0, z, limit=200)[0]


def rs(z, h, omb, omc, model, p):
    """Ses ufku / sound horizon [Mpc] from z to infinity."""
    def integ(x):
        R = 3 * omb / (4 * OMG_GAMMA) / (1 + x)
        cs = 1 / np.sqrt(3 * (1 + R))
        return cs / E(x, h, omb, omc, model, p)
    return C / (100 * h) * quad(integ, z, np.inf, limit=400)[0]


def z_drag(omb, omm):
    b1 = 0.313 * omm**-0.419 * (1 + 0.607 * omm**0.674)
    b2 = 0.238 * omm**0.223
    return 1291 * omm**0.251 / (1 + 0.659 * omm**0.828) * (1 + b1 * omb**b2)


def z_star(omb, omm):
    g1 = 0.0783 * omb**-0.238 / (1 + 39.5 * omb**0.763)
    g2 = 0.560 / (1 + 21.1 * omb**1.81)
    return 1048 * (1 + 0.00124 * omb**-0.738) * (1 + g1 * omm**g2)


# Kalibrasyon / calibration at Planck 2018 reference cosmology
_REF = (0.6736, 0.02237, 0.1200)
_h, _b, _c = _REF
_rd_raw = rs(z_drag(_b, _b + _c), _h, _b, _c, "lcdm", ())
CAL_RD = 147.05 / _rd_raw * 1.0   # DESI Eq. 2 normalisation uses omega_bc=0.1432
# Eq.2 reference is omega_b=0.02236, omega_bc=0.1432 -> recompute exactly there:
_rd_raw2 = rs(z_drag(0.02236, 0.1432), _h, 0.02236, 0.1432 - 0.02236, "lcdm", ())
CAL_RD = 147.05 / _rd_raw2
_zs = z_star(_b, _b + _c)
_th_raw = 100 * rs(_zs, _h, _b, _c, "lcdm", ()) / DM(_zs, _h, _b, _c, "lcdm", ())
CAL_TH = THETA / _th_raw


def chi2(theta, model):
    h, omb, omc = theta[:3]
    p = tuple(theta[3:])
    if not (0.5 < h < 0.9 and 0.015 < omb < 0.03 and 0.05 < omc < 0.2):
        return 1e10
    if model == "cpl":
        w0, wa = p
        if not (-3 < w0 < 1 and -5 < wa < 3) or w0 + wa > 0:
            return 1e10
    if model == "log":
        eps, om, ph = p
        if not (0 <= eps <= 1 and 0.5 <= om <= 20 and 0 <= ph < np.pi):
            return 1e10
    args = (h, omb, omc, model, p)
    try:
        rd = CAL_RD * rs(z_drag(omb, omb + omc), *args)
        c2 = ((C / (100 * h) * quad(lambda x: 1 / E(x, *args), 0, BGS[0])[0]) ** 2
              * BGS[0] * C / (100 * h) / E(BGS[0], *args)) ** (1 / 3)
        c2 = ((c2 / rd - BGS[1]) / BGS[2]) ** 2
        for z, dm, sdm, dh, sdh, r in ANI:
            m = np.array([DM(z, *args) / rd, C / (100 * h) / E(z, *args) / rd])
            d = m - np.array([dm, dh])
            cov = np.array([[sdm**2, r * sdm * sdh], [r * sdm * sdh, sdh**2]])
            c2 += d @ np.linalg.solve(cov, d)
        zs = z_star(omb, omb + omc)
        th = CAL_TH * 100 * rs(zs, *args) / DM(zs, *args)
        c2 += ((th - THETA) / S_THETA) ** 2 + ((omb - OMB_BBN) / S_OMB) ** 2
    except Exception:
        return 1e10
    return c2 if np.isfinite(c2) else 1e10



# ---------------- Hızlı ızgara tabanlı hesap / fast grid-based evaluation ----------------
_X = np.linspace(0.0, np.log(1 + 1e7), 40000)   # x = ln(1+z)


def _grids(h, omb, omc, model, p):
    z = np.expm1(_X)
    Ez = E(z, h, omb, omc, model, p)
    dc = np.concatenate([[0], np.cumsum(0.5 * ((1 + z[1:]) / Ez[1:] + (1 + z[:-1]) / Ez[:-1]) * np.diff(_X))])
    R = 3 * omb / (4 * OMG_GAMMA) / (1 + z)
    g = (1 + z) / np.sqrt(3 * (1 + R)) / Ez
    seg = 0.5 * (g[1:] + g[:-1]) * np.diff(_X)
    rsx = np.concatenate([np.cumsum(seg[::-1])[::-1], [0]])
    return z, Ez, dc * C / (100 * h), rsx * C / (100 * h)


def chi2_fast(theta, model, eps_max=1.0):
    h, omb, omc = theta[:3]
    p = tuple(theta[3:])
    if not (0.5 < h < 0.9 and 0.015 < omb < 0.03 and 0.05 < omc < 0.2):
        return 1e10
    if model == "cpl":
        w0, wa = p
        if not (-3 < w0 < 1 and -5 < wa < 3) or w0 + wa > 0:
            return 1e10
    if model == "log":
        eps, om, ph = p
        if not (0 <= eps <= eps_max and 0.5 <= om <= 20 and 0 <= ph < np.pi):
            return 1e10
    with np.errstate(all="ignore"):
        z, Ez, dm, rsg = _grids(h, omb, omc, model, p)
    if not np.all(np.isfinite(dm)):
        return 1e10
    lz = np.log1p
    DMf = lambda zz: np.interp(lz(zz), _X, dm)
    RSf = lambda zz: np.interp(lz(zz), _X, rsg)
    Ef = lambda zz: E(zz, h, omb, omc, model, p)
    rd = CAL_RD_F * RSf(z_drag(omb, omb + omc))
    zb = BGS[0]
    dv = (DMf(zb) ** 2 * zb * C / (100 * h) / Ef(zb)) ** (1 / 3)
    c2 = ((dv / rd - BGS[1]) / BGS[2]) ** 2
    for zz, dmo, sdm, dho, sdh, r in ANI:
        d = np.array([DMf(zz) / rd - dmo, C / (100 * h) / Ef(zz) / rd - dho])
        cov = np.array([[sdm**2, r * sdm * sdh], [r * sdm * sdh, sdh**2]])
        c2 += d @ np.linalg.solve(cov, d)
    zs = z_star(omb, omb + omc)
    th = CAL_TH_F * 100 * RSf(zs) / DMf(zs)
    c2 += ((th - THETA) / S_THETA) ** 2 + ((omb - OMB_BBN) / S_OMB) ** 2
    return c2 if np.isfinite(c2) else 1e10


def _cal_fast():
    z, Ez, dm, rsg = _grids(_h, 0.02236, 0.1432 - 0.02236, "lcdm", ())
    crd = 147.05 / np.interp(np.log1p(z_drag(0.02236, 0.1432)), _X, rsg)
    z, Ez, dm, rsg = _grids(_h, _b, _c, "lcdm", ())
    zs = z_star(_b, _b + _c)
    cth = THETA / (100 * np.interp(np.log1p(zs), _X, rsg) / np.interp(np.log1p(zs), _X, dm))
    return crd, cth


CAL_RD_F, CAL_TH_F = _cal_fast()


def fit(model, starts):
    best = None
    for x0 in starts:
        r = minimize(chi2_fast, x0, args=(model,), method="Nelder-Mead",
                     options=dict(maxiter=6000, maxfev=12000, xatol=1e-6, fatol=1e-6))
        if best is None or r.fun < best.fun:
            best = r
    return best


if __name__ == "__main__":
    print(f"Kalibrasyon: CAL_RD={CAL_RD:.5f}, CAL_TH={CAL_TH:.5f}")
    base = [0.68, 0.0222, 0.118]
    res = {}
    res["lcdm"] = fit("lcdm", [base])
    res["cpl"] = fit("cpl", [base + [-0.8, -0.5], base + [-0.4, -1.7], base + [-1.0, 0.0]])
    starts = []
    for eps in (0.1, 0.3, 0.6):
        for om in (1.0, 2.0, 3.6, 6.0, 12.0):
            for ph in (0.3, 0.9, 1.5, 2.4):
                starts.append(base + [eps, om, ph])
    res["log"] = fit("log", starts)
    k = {"lcdm": 3, "cpl": 5, "log": 6}
    print(f"N = {N_DATA}")
    for m in ("lcdm", "cpl", "log"):
        r = res[m]
        c2 = r.fun
        print(f"{m:5s} chi2={c2:8.3f}  AIC={c2+2*k[m]:8.3f}  BIC={c2+k[m]*np.log(N_DATA):8.3f}  x={np.round(r.x,4)}")
    eps, om, ph = res["log"].x[3:]
    print(f"log model: w0={-1+eps*np.sin(ph)**2:.3f}, wa={-eps*om*np.sin(2*ph):.3f}, "
          f"Om={(res['log'].x[1]+res['log'].x[2])/res['log'].x[0]**2:.4f}")
    w0, wa = res["cpl"].x[3:]
    print(f"CPL: w0={w0:.3f}, wa={wa:.3f}, Om={(res['cpl'].x[1]+res['cpl'].x[2])/res['cpl'].x[0]**2:.4f}")
    np.save("uyum_sonuclari.npy", {m: res[m].x for m in res}, allow_pickle=True)
