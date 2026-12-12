# -*- coding: utf-8 -*-
"""
sabitkuantum48.py — Makale 48 hazırlığı: sabit eğimli potansiyelin kuantum çerçeveye (Wheeler–DeWitt + sınırsızlık) uyarlanması.

Model (egim48): V(s, R) = −A s^{-2} R^{-4} + B s^{-n_U} R^{-q}; φ = ln s/√2, ρ = ln R (κ = 1).  Vadi ρ* = δ√2 φ, δ = (2−n_U)/(q−4);
vadide V ∝ −e^{−√2 n φ}, n = 2 + 4δ.  Tam simetri (n_U = 3): φ → φ + Δ, ρ → ρ + δ√2 Δ, uzunluklar × e^{√2 n Δ/2}.
(1) Wheeler–DeWitt, genel c:  X = (√6A − cφ)/κ_c, T = (cA − √6φ)/κ_c, κ_c = √(c²−6):  ψ = Z_{iν}(z), z = (2√(2V0)/κ_c) e^{κ_c X/2}, ν = 2ω/κ_c
(2) Tek alanlı etkin potansiyelde kapalı biçimler (ε = n²) ve bağımsız sayısal denetim
(3) İki alanlı (dilaton + yarıçap) açık çözüm: vadide kalıyor mu, etkin ε ne?   (4) Karmaşık eyerin doğrudan denetimi (q = 40)
(5) Kuantum düzeltmeleri (yarıçap modülünün sıfır nokta enerjisi)
"""
import numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
src = open("./olcu48.py", encoding="utf-8").read()
exec(src[:src.index('p_("(1) Kapalı evren')])
out = []
mp.mp.dps = 30
b = 2*np.sqrt(2.0)
def ns_of_n(n):
    c = n*np.sqrt(2.0); return 1 + 2*c*(c - b)/(c*c - 2)

# ------------------------------------------------------------------ (1)
p_("(1) Wheeler–DeWitt, sabit eğimli potansiyel V = −V0 e^{−cφ_s}, c = √2 n")
V0 = 1.0
for n in [2.0, 1.9766]:
    c = mp.mpf(str(n))*mp.sqrt(2); kc = mp.sqrt(c*c - 6)
    def Psi(A, fs, fT, E, k):
        X = (mp.sqrt(6)*A - c*fs)/kc; T = (c*A - mp.sqrt(6)*fs)/kc
        nu = 2*mp.sqrt(E*E - k*k)/kc
        return mp.e**(-1j*E*T + 1j*k*fT)*mp.hankel1(1j*nu, 2*mp.sqrt(2*V0)/kc*mp.e**(kc*X/2))
    E, k, A, fs, fT = [mp.mpf(v) for v in ("1.7", "0.6", "0.3", "-0.4", "0.2")]; h = mp.mpf("1e-8")
    d2 = lambda i: (Psi(A + h*(i == 0), fs + h*(i == 1), fT + h*(i == 2), E, k) - 2*Psi(A, fs, fT, E, k)
                    + Psi(A - h*(i == 0), fs - h*(i == 1), fT - h*(i == 2), E, k))/h**2
    pot = 2*V0*mp.e**(mp.sqrt(6)*A - c*fs)
    res = abs(d2(0) - d2(1) - d2(2) - pot*Psi(A, fs, fT, E, k))/abs(pot*Psi(A, fs, fT, E, k))
    c = float(c); kc = float(kc)
    p_(f"   n = {n}: c = {c:.5f}, κ_c = {kc:.5f}; KTD bağıl artığı = {float(res):.1e}; ν = {2/kc:.4f}·ω; ikinci bileşen e^(−2πν) = e^(−{4*np.pi/kc:.3f} ω);"
       f" yayılan pencere 0° … arccos(√6/c) = {np.degrees(np.arccos(np.sqrt(6)/c)):.3f}°")
p_("   => çözüm aynı biçimdedir; pencerenin üst sınırı 30°'den 28,80°'ye iner (LMT yönüyle çakışma yalnız tam tek döngüde).")

# ------------------------------------------------------------------ (2)
p_("\n(2) Tek alanlı etkin potansiyelle sınırsızlık eyeri: kapalı biçimler ve bağımsız denetim")
p_("     n        n_s       ε = n²    c φI = −πε/(ε−1)   arg τ_c       T_c        a0 = α      Re S_E·|V_SP|    Im a0/|a0| (doğrudan)   klasikleşme üssü (ε−3)/(ε−1)")
for n in [1.97431, 1.97662, 1.97893, 2.0]:
    c = n*np.sqrt(2); eps = n*n
    Tc, al, Ireg = open_universe(c)
    phiI = -np.pi*eps/((eps - 1)*c); ReS = 4*np.pi**2*np.cos(np.pi*eps/(eps - 1))*Ireg
    try:
        a0, tc, t, Yv, pp, co = a0_of(c, phiI, Tc*np.exp(-1j*np.pi/(2*(eps - 1)))); Fv = f"{a0.imag/abs(a0):+.1e}"
    except Exception as e:
        Fv = "hesaplanamadı"
    p_(f"   {n:.5f}   {ns_of_n(n):.4f}   {eps:.5f}     {c*phiI:+.5f}        {-90/(eps-1):+.3f}°    {Tc:.5f}    {al:.4f}      {ReS:+8.1f}           {Fv}                 {(eps-3)/(eps-1):.4f}")
p_("   => eyer noktası sabit eğimli potansiyelde de vardır (ε = 3,907 > 3); ağırlık exp(+2|Re S_E|/|V_SP|), tek döngüye göre biraz daha büyük.")

# ------------------------------------------------------------------ (3)
def make2(q, nU=3.0):
    dl = (2 - nU)/(q - 4); A = 1/(1 - 4/q); B = 4*A/q
    s2 = np.sqrt(2.0)
    def V(ph, rh):
        v1 = -A*np.exp(-2*s2*ph - 4*rh); v2 = B*np.exp(-nU*s2*ph - q*rh)
        return v1 + v2, -(2*s2*v1 + nU*s2*v2), -(4*v1 + q*v2)
    def rhs(t, y):                                     # açık evren, Lorentz zamanı T (karmaşık T için de geçerli)
        a, ad, ph, phd, rh, rhd = y
        v, vp, vr = V(ph, rh)
        return [ad, -(a/3)*(phd*phd + rhd*rhd - v), phd, -3*ad/a*phd - vp, rhd, -3*ad/a*rhd - vr]
    return V, rhs, dl
def open2(q, eta, x_end=1e-9):
    V, rhs, dl = make2(q); n = 2 + 4*dl; cn = np.sqrt(2)*n
    t0 = 1e-4; v, vp, vr = V(0.0, eta)
    y0 = [t0 + v*t0**3/18, 1 + v*t0**2/6, -vp*t0**2/8, -vp*t0/4, eta - vr*t0**2/8, -vr*t0/4]
    def small(t, y): return y[3] + 40.0/cn
    small.terminal = True; small.direction = -1
    sol = solve_ivp(rhs, [t0, 50], y0, events=[small], rtol=1e-12, atol=1e-15, method="DOP853")
    t1 = sol.t[-1]; y1 = sol.y[:, -1]
    Tc = t1 + 1.0/((cn/2)*(-y1[3]))
    for _ in range(60):
        s0, s1 = -np.log(Tc - t1), -np.log(x_end)
        so = solve_ivp(lambda s, y: np.exp(-s)*np.array(rhs(0, y)), [s0, s1], y1, rtol=1e-12, atol=1e-15, method="DOP853", dense_output=True)
        ye = so.y[:, -1]; xe = np.exp(-so.t[-1])
        Tn = (Tc - xe) + 1.0/((cn/2)*(-ye[3]))
        if abs(Tn - Tc) < 1e-13: break
        Tc = Tn
    eps_eff = n*n/(1 + 2*dl*dl); p = 1/eps_eff
    ss = np.linspace(-np.log(1e-3), -np.log(1e-8), 4000); Y = so.sol(ss); x = np.exp(-ss); qq = x**(1 - 3*p)
    D = Y[4] - dl*np.sqrt(2)*Y[2]
    osc = np.std(D - np.polyval(np.polyfit(ss, D, 3), ss))
    epsx = (Y[3]**2 + Y[5]**2)/(2*(Y[1]/Y[0])**2)
    eps_inf = np.polyfit(qq, epsx, 3)[-1]
    al = np.polyfit(qq, Y[0]*x**(-p), 3)[-1]
    return dict(Tc=Tc, eps=eps_inf, al=al, osc=osc, D=D[-1], n=n, dl=dl, eps_eff=eps_eff, so=so, rhs=rhs)
p_("\n(3) İki alanlı açık çözüm (dilaton + yarıçap modülü): vadide kalma ve etkin ε")
tuned = {}
for q in [40.0, 175.0]:
    etas = np.linspace(-0.01, 0.01, 41); oscs = [open2(q, e)["osc"] for e in etas]
    eta = etas[int(np.argmin(oscs))]; r = open2(q, eta); r0 = open2(q, 0.0); tuned[q] = (eta, r)
    Tc1, al1, _ = open_universe(np.sqrt(2*r["eps_eff"]))
    p_(f"   q = {q:.0f}: n = {r['n']:.5f}, δ = {r['dl']:+.5f};  ρ_SP ayarı η = {eta:+.4f}: yarıçap salınımı (rms) {r['osc']:.1e} (η = 0'da {r0['osc']:.1e}); vadiden sabit kayma D = {r['D']:+.2e}")
    p_(f"            ε (x → 0'a uzatılmış) = {r['eps']:.4f} (beklenen n²/(1+2δ²) = {r['eps_eff']:.4f});  T_c = {r['Tc']:.5f} (tek alan etkin: {Tc1:.5f});  α = {r['al']:.4f} (tek alan: {al1:.4f})")
p_("   => gerçek (açık) çözümde ağır yarıçap modülü vadiyi izler; iki alanlı çözüm tek alanlı etkin potansiyelin çözümüne iner.")

# ------------------------------------------------------------------ (4)
p_("\n(4) Kapalı evren eyeri, iki alan: açık çözümün çöküş çevresinde θ0 = πε/(2(ε−1)) kadar döndürülmesi (simetri görüntüsü)")
p_("    a_kapalı = i e^{−iθ0} a_açık(T),  T_c − T = (−t) e^{iθ0};  φ_kapalı = φ_açık + iφI,  ρ_kapalı = ρ_açık + iδ√2 φI")
for q in [40.0, 175.0]:
    eta, r = tuned[q]; rhs = r["rhs"]; eps_eff = r["eps_eff"]; n = r["n"]; dl = r["dl"]
    th0 = np.pi*eps_eff/(2*(eps_eff - 1)); phiI = -2*th0/(np.sqrt(2)*n)
    for xr in [0.02, 0.002]:
        y = r["so"].sol(-np.log(xr)).astype(complex)
        arc = solve_ivp(lambda th, yy: (-1j*xr*np.exp(1j*th))*np.array(rhs(0, yy)), [0, th0], y, rtol=1e-11, atol=1e-14, method="DOP853")
        y = arc.y[:, -1]
        rad = solve_ivp(lambda sg, yy: (np.exp(-sg)*np.exp(1j*th0))*np.array(rhs(0, yy)), [-np.log(xr), -np.log(1e-6)], y, rtol=1e-11, atol=1e-14,
                        method="DOP853", dense_output=True)
        line = f"   q = {q:.0f}, dönüş yarıçapı x = {xr}:"
        for tt in [xr, 1e-4, 1e-6]:
            yy = rad.sol(-np.log(tt)); ac = 1j*np.exp(-1j*th0)*yy[0]
            line += f"  [−t = {tt:.0e}: Im a/Re a = {ac.imag/ac.real:+.1e}, Im φ = {(yy[2] + 1j*phiI).imag:+.1e}, Im ρ = {(yy[4] + 1j*dl*np.sqrt(2)*phiI).imag:+.1e}]"
        p_(line)
p_("    (karşılaştırma, tek alan ε = 4: −t = 1e-2'de Im a/Re a = −0,12; 1e-3'te −0,055; sönme üssü (ε−3)/(ε−1) k e-katı başına)")

# ------------------------------------------------------------------ (5)
p_("\n(5) Kuantum düzeltmeleri")
eps = 1.9766**2
p_(f"   yarıçap modülünün sıfır nokta enerjisi (Hubble hacmi başına m_R/2): ΔV/|V| ≈ [3/(8π(ε−3))]·(m_R/H)·(H/M_Pl)² = {3/(8*np.pi*(eps-3))*25.9:.1f}·(H/M_Pl)²")
for H in [1e-5, 1e-8]:
    p_(f"      H = {H:.0e} M_Pl: ΔV/|V| ≈ {3/(8*np.pi*(eps-3))*25.9*H*H:.1e}  (eğimi değiştirmek için gereken ölçek ~1e-3)")
p_("   yarıçap modülü ağırdır (m_R/H ≈ 26): kendi pertürbasyonları ufuk dışında büyümez; gözlenebilir eş eğrilik bırakmaz.")
p_("   döngü açılımı: vadide iki döngü/tek döngü oranı r = 4/q = %2,3 ve s'den bağımsız; ölçünün seçtiği s_SP → ∞ sınırında denetim iyileşir.")
open("./sabitkuantum48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
