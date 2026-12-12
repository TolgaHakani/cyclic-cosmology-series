# -*- coding: utf-8 -*-
"""Makale 48 hazırlık — "Ateşten önce" kuramının açıklarını denklemlerle sınama.

A1  Potansiyelin kaynağı: cins-h sicim vakum enerjisi Einstein çerçevesinde V_E = Λ_h^(4) V_str^(h-1) s^-(h+1)
    (s = V_str/g_s², sicim birimleri).  h = 1 (tek döngü) → n = 2.  T'ye bağlılık (m) Scherk–Schwarz yarıçapının
    hangi modulus olduğuna bağlı.
A2  n_s'nin kırmızı sapması nereden: (i) ağaç düzeyi katkı (n = 1) karışımı → kayma (running);
    (ii) tam heterotik Kähler (ξ ≠ 0) altında b ve c birlikte; (iii) iki döngü (n = 3) karışımı.
A3  EFT geçerliliği sonsuz geçmişte: g_s, V_str (sicim birimi), H/M_s, H/M_KK üstelleri.
A4  Geriye doğru dinamik: düz izotrop, düz + kayma (shear), düz + T hızı, açık, kapalı.
A5  Kinasyon (kinetik baskın) geçmişte üç çerçevede tamlık.
A6  Kuantum kararlılık: hiçlik kabarcığı (bubble of nothing) eylemi B ∝ R_str² s ve geçmiş ışık konisinde beklenen sayı.
Birimler: 8πG = 1 (M_Pl = 1). Çıktı: acik48_cikti.txt
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as sp

out = []; p_ = out.append
r2, r23, r3 = np.sqrt(2), np.sqrt(2/3), np.sqrt(3)
NS, SNS = 0.9682, 0.0032

def ns_an(b, c):                       # Makale 47, denk. (kinetik bağlaşımlı entropik mod)
    p = 2/c**2; n = (p - b/c)/(1 - p); return 4 - abs(2*n - 1)

# ------------------------------------------------------------------ A1
p_("A1  Cins sayımı: V_E = Λ_h^(4) · V_str^(h−1) · s^−(h+1)")
S_, Vs, g, h, Lam = sp.symbols('s V_str g_s h Lambda', positive=True)
# sicim çerçevesi: √g_str e^{(2h-2)Φ} Λ^(4);  e^{-2Φ} = s/V_str;  g_E = s g_str  →  √g_str = s^-2 √g_E
VE = Lam*S_**-2*(Vs/S_)**(h - 1)
p_(f"    sympy: V_E = {sp.simplify(VE)}")
for hh, ad in ((0, "ağaç"), (1, "tek döngü"), (2, "iki döngü")):
    n = hh + 1; c = r2*n
    p_(f"    h={hh} ({ad}): n={n}, c={c:.4f}, ekpiroz (c>√6={np.sqrt(6):.3f}): {c > np.sqrt(6)}, b/c={2*r2/c:.3f}")
p_("    Sonuç: dilatonun kinetik bağlaşımı (b = 2√2) ile tam eşleşen tek düzey tek döngüdür: c = b ⇔ h = 1.")
p_("    Ağaç düzeyi c = √2 < √6 ekpiroz üretmez; iki döngü c = 3√2 > b mavi tayf verir.")
# T bağlılığı: Λ_1^(4) ∝ R^-4 (4B Casimir, Benakli 2026 denk. 17.16); R hangi modülüs?
p_("    T bağlılığı (Λ_1^(4) ∝ −R_SS^-4):")
for lab, m in (("R_SS sabit/ayrı ve ağır modülüs", 0.0), ("R_SS = genel hacim yarıçapı (t ∝ R²)", 2.0)):
    th = np.degrees(np.arctan2(r23*m, r2*2)); c = np.hypot(r2*2, r23*m); be = 2*r2*np.cos(np.radians(th))
    p_(f"      {lab}: m={m}, θ={th:.1f}°, c={c:.3f}, b/c={be/c:.3f}, n_s={ns_an(be, c):.3f}")
# R_SS dinamik radyon (kanonik ρ_r = κ ln R): V ∝ s^-2 e^{-4 ln R}; κ = 1 (5B→4B ölçekte tek daire için √(3/2)'ye yakın)
for kap in (np.sqrt(3/2), 1.0):
    cr = 4/kap; c = np.hypot(2*2/r2*1.0*1, cr) if False else np.hypot(r2*2, cr)
    be = 2*r2*(r2*2)/c
    p_(f"      R_SS serbest radyon (κ={kap:.3f}): c={c:.3f}, b/c={be/c:.3f}, n_s={ns_an(be, c):.3f}  → dışlanır")
p_("    => Tek döngü potansiyeli ancak SS yarıçapı ağır (kararlı) ve genel hacimden bağımsızsa pencereye girer.")

# ------------------------------------------------------------------ A2
p_("\nA2  Kırmızı sapmanın kaynağı (gözlenen n_s = 0,9682 ± 0,0032)")
# (i) ağaç karışımı: V = −A s^-2 (1 + x s/s*) ; etkin n = 2 − x/(1+x); x ∝ s → dx/dφ_S = √2 x
for ns_t in (NS,):
    nreq = brentq(lambda x: -2*x*(2-x)/(x*x-1) - (ns_t-1), 1.8, 2.0)
    x = (2 - nreq)/(nreq - 1)                       # 2 − x/(1+x) = nreq
    dn = -r2*x/(1 + x)**2                           # dn/dφ_S
    dc = r2*dn
    # Makale 47: α_s ≈ −0,94 dc/dφ ; dφ/d ln k = −0,96 → işaret dc/dφ ile
    alpha = -0.94*dc
    p_(f"    (i) ağaç karışımı: gereken n={nreq:.4f} → x={x:.4f}, dc/dφ={dc:+.4f}, α_s≈{alpha:+.4f} (Planck: −0,0045±0,0067) → dışlanır")
# (ii) tam Kähler: K = −3 ln[s^{4/3} − (s−y)^{4/3}], V = −A s^-2 (y'den bağımsız), gradyan yörüngesi
s, y = sp.symbols('s y', positive=True)
K = -3*sp.log(s**sp.Rational(4, 3) - (s - y)**sp.Rational(4, 3))
X = [s, y]
G = sp.Matrix(2, 2, lambda i, j: sp.Rational(1, 2)*sp.diff(K, X[i], X[j]))
Gf = sp.lambdify((s, y), G, 'numpy')
dG = [sp.lambdify((s, y), sp.diff(G, X[k]), 'numpy') for k in range(2)]
def bc_xi(xi, n=2.0):
    sv, yv = 1.0, xi
    Gm = np.array(Gf(sv, yv), float); Gi = np.linalg.inv(Gm)
    dl = np.array([n/sv, 0.0])                        # ∂ ln|V|
    c = np.sqrt(dl @ Gi @ dl)
    u = -(Gi @ dl)/c                                  # yörünge (ileri zaman: |V| büyür → s azalır) birim vektör
    D = sum(u[k]*np.array(dG[k](sv, yv), float) for k in range(2))
    ev = np.linalg.eigvals(Gi @ D)                    # A^-1 dA/dφ ; e^{-bφ} → b = −λ (ileri yönde φ azaldığı için işaret)
    b = np.max(np.abs(ev.real))
    return b, c, u
p_("    (ii) tam Kähler, V = −A s^−2 (tek döngü), gradyan yörüngesi:")
p_("         ξ       c        b        b/c−1     n_s")
rows = []
for xi in (1e-4, 0.01, 0.02, 0.05, 0.08, 0.10, 0.15, 0.2, 0.3):
    b, c, u = bc_xi(xi); rows.append((xi, b, c)); p_(f"       {xi:6.3f}  {c:.5f}  {b:.5f}  {b/c-1:+.5f}  {ns_an(b, c):.4f}")
# n_s = gözlenen için gereken ξ
f = lambda xi: ns_an(*bc_xi(xi)[:2]) - NS
try:
    xs = brentq(f, 1e-3, 0.6); xlo = brentq(lambda x: ns_an(*bc_xi(x)[:2]) - (NS+SNS), 1e-3, 0.6)
    xhi = brentq(lambda x: ns_an(*bc_xi(x)[:2]) - (NS-SNS), 1e-3, 0.6)
    p_(f"    => n=2 tam tek döngüde gözlenen n_s, ξ_CMB = {xs:.4f} (1σ: {xlo:.4f}–{xhi:.4f}) ile elde edilir.")
    XI_CMB = xs
except ValueError as e:
    p_(f"    => ξ ile n_s gözleneni vermiyor ({e})"); XI_CMB = None
# (iii) iki döngü karışımı: n_etkin > 2 → b/c < 1 → mavi
p_("    (iii) iki döngü (n = 3) karışımı n_etkin'i 2'nin üstüne iter → mavi; dışlanır.")

# ξ'nin CMB bandındaki değişimi ve kayma (running): ξ ∝ y/s ; gradyan yörüngesinde dlnξ/dφ
if XI_CMB:
    def dlnxi_dphi(xi):
        b, c, u = bc_xi(xi); return u[1]/xi - u[0]/1.0    # s=1, y=ξ
    def ns_of(xi): return ns_an(*bc_xi(xi)[:2])
    h_ = 1e-4*XI_CMB
    dns_dlnxi = (ns_of(XI_CMB*(1+1e-3)) - ns_of(XI_CMB*(1-1e-3)))/(2e-3)
    dlx = dlnxi_dphi(XI_CMB)                      # ileri zamanda φ yörünge boyunca azalır? u ileri yön birim → dφ>0 ileri
    alpha = dns_dlnxi*dlx*(-0.96)                 # dφ/d ln k = −0,96 (Makale 47); işaret uzlaşımı: ileri zaman = +φ yayı
    p_(f"    ξ_CMB'de d ln ξ/dφ = {dlx:+.3f}, dn_s/d ln ξ = {dns_dlnxi:+.4f} → |α_s| ≈ {abs(alpha):.4f} (Planck 1σ ≈ 0,0067)")
    p_(f"    CMB bandında (7,7 M_Pl) ξ ×{np.exp(abs(dlx)*7.7):.1e} değişir → ξ yolu kayma sınırıyla dışlanır.")
# (iv) sabit küçük sapma: SS yarıçapı kararlı değeri dilatona zayıf bağlı R* ∝ s^δ → n_etkin = 2 + 4δ (kayma yok)
nreq = brentq(lambda x: -2*x*(2-x)/(x*x-1) - (NS-1), 1.8, 2.0)
p_(f"    (iv) sabit sapma: V ∝ −s^-2 R*^-4, R* ∝ s^δ → n = 2 + 4δ; gözlenen için δ = {(nreq-2)/4:+.4f} (kayma ≈ 0).")
p_("         Bu, SS yarıçapını sabitleyen mekanizmanın dilatona %0,6 düzeyinde bağlı olmasını ister; doğal ama türetilmedi.")

# ------------------------------------------------------------------ A3
p_("\nA3  Sonsuz geçmişte EFT geçerliliği (ln X = k_X · L, L = ln(−t_E) → ∞ geçmiş)")
p_("     θ      g_s²     V_str    H/M_s    H/M_KK   (eğim; <0 geçmişte sönüyor = iyi, V_str için ≥0 iyi)")
def eft(theta, c):
    th = np.radians(theta); ks = r2*np.cos(th)*(2/c); kt = r23*np.sin(th)*(2/c)
    kV = 3*kt; kg = kV - ks                        # V_str = t³ ; g_s² = V_str/s
    kMs = -0.5*ks; kKK = kMs - kV/6                # M_s/M_Pl ∝ s^-1/2 ; M_KK ∝ M_s V_str^-1/6
    kH = -1.0
    return kg, kV, kH - kMs, kH - kKK
for th in (0, 10, 20, 28, -10, -20, -28):
    be = 2*r2*np.cos(np.radians(abs(th))); c = be*(1 - 0.0118)
    kg, kV, a, b_ = eft(th, c)
    ok = kg < 0 and kV >= -1e-12 and a < 0 and b_ < 0
    p_(f"    {th:+4d}°  {kg:+.3f}   {kV:+.3f}   {a:+.3f}   {b_:+.3f}   {'denetimde' if ok else 'DENETİM DIŞI'}")
p_("    => θ < 0 dalında V_str (sicim birimi) geçmişte sıfıra gider: α' düzeltmeleri büyür. Denetimli pencere θ ∈ [0°, 28,9°].")

# ------------------------------------------------------------------ A4
p_("\nA4  Geriye doğru dinamik (gerçek zamanda t → −∞)")
def _bw(n, Om_sig, Om_k, v2frac, tau_max, dv=0.0):
    """Logaritmik zaman τ = ln(t/t0) (t0<0; τ→∞ geçmiş). Değişkenler: φ_i, w_i = t φ̇_i, h = t H, ln a."""
    c = r2*n; pexp = 2/c**2; phi1_0 = 0.0; V0 = 1.0
    V = lambda f: -V0*np.exp(-c*f); dV = lambda f: c*V0*np.exp(-c*f)
    t0 = -np.sqrt(2*(1 - 3*pexp)/(c**2*V0)); H0 = pexp/t0; v1 = (2/c)/t0*(1 + dv)
    rho_sig = Om_sig*3*H0**2; v2 = -np.sign(v2frac)*np.sqrt(2*abs(v2frac)*3*H0**2) if v2frac else 0.0
    k = -np.sign(Om_k) if Om_k else 0.0
    a0 = np.sqrt(1/(abs(Om_k)*3*H0**2)) if Om_k else 1.0
    H0c = -np.sqrt(max((0.5*v1**2 + V(phi1_0) + rho_sig + 0.5*v2**2)/3 - k/a0**2, 1e-300))
    Sig = rho_sig*a0**6
    def rad(tau, Y):                                # 3h² = ½Σw² + t²V + t²ρ_σ − 3k t²/a²  (kısıt)
        f1, f2, w1, w2, la = Y; t2 = (t0*np.exp(tau))**2; a = np.exp(la)
        return 0.5*(w1**2 + w2**2) + t2*V(f1) + t2*Sig/a**6 - 3*k*t2/a**2
    def rhs(tau, Y):
        f1, f2, w1, w2, la = Y; t2 = (t0*np.exp(tau))**2
        h = np.sqrt(max(rad(tau, Y), 0.0)/3)
        return [w1, w2, w1 - 3*h*w1 - t2*dV(f1), w2 - 3*h*w2, h]
    ev = lambda tau, Y: rad(tau, Y) - 1e-12; ev.terminal = True; ev.direction = -1
    Y0 = [phi1_0, 0.0, t0*v1, t0*v2, np.log(a0)]
    sol = solve_ivp(rhs, [0, tau_max], Y0, method='DOP853', rtol=1e-11, atol=1e-14, events=ev)
    f1, f2, w1, w2, la = sol.y[:, -1]; tau = sol.t[-1]; t2 = (t0*np.exp(tau))**2; a = np.exp(la)
    h = np.sqrt(max(rad(tau, sol.y[:, -1]), 0)/3)
    rV = t2*abs(V(f1)); rK = 0.5*(w1**2 + w2**2); rS = t2*Sig/a**6; rk = t2*3*abs(k)/a**2
    tot = rV + rK + rS + rk
    return dict(turned=sol.status == 1, tau=tau, ln_s=r2*f1, ln_xi=r23*f2 - r2*f1, lnVstr=3*r23*f2,
                frac=np.array([rV, rK, rS, rk])/tot, w=(w1, w2), h=h)

def backward(n=1.976, Om_sig=0.0, Om_k=0.0, v2frac=0.0, tau_max=60.0, dv=0.0, lab=""):
    res = _bw(n, Om_sig, Om_k, v2frac, tau_max, dv)
    st = ("H = 0: daha geçmişte genişleyen evre → tekil başlangıç (EKSİK)" if res['turned'] else "H < 0 sürüyor (tam)")
    p_(f"    {lab:40s}: τ_son = {res['tau']:6.1f}, {st}")
    p_(f"       Δln s = {res['ln_s']:+.2f}, Δln ξ = {res['ln_xi']:+.2f}, ln V_str = {res['lnVstr']:+.2f};"
       f"  kesirler |V|,kin,kayma,eğrilik = {np.round(res['frac'], 3)}")
    return res
p_("    Ölçekleme çözümü geriye doğru eyer noktasıdır: φ̇'nin ölçekleme değerinden küçük bir sapması iki ayrı geçmiş verir.")
for dv in (+1e-8, -1e-8, +1e-3, -1e-3):
    backward(dv=dv, lab=f"düz, izotrop, δφ̇/φ̇ = {dv:+.0e}")
p_("    (Not: H Friedmann kısıtından hesaplanır; Raychaudhuri ile ilerletmek kısıtı bozan üstel bir mod üretir.)")
backward(dv=1e-6, Om_sig=1e-6, lab="düz + kayma 1e-6, δ>0")
backward(dv=1e-6, Om_sig=1e-2, lab="düz + kayma 1e-2, δ>0")
backward(dv=1e-6, Om_k=+1e-6, tau_max=400, lab="açık Ω_k=1e-6, δ>0")
backward(dv=1e-6, Om_k=+1e-2, tau_max=400, lab="açık Ω_k=1e-2, δ>0")
backward(dv=1e-6, Om_k=-1e-6, tau_max=400, lab="kapalı Ω_k=−1e-6, δ>0")
p_("    T-hızı kesri ile geçmiş kinasyon yönü ψ (δ>0 kolunda; ξ→0, g_s→0, V_str↛0 için 0° ≤ ψ < 30°):")
for fr in (1e-10, 1e-6, 1e-3, 1e-2):
    for sg in (+1, -1):
        r = _bw(1.976, 0, 0, sg*fr, 80.0, dv=1e-4); w1, w2 = r['w']
        psi = np.degrees(np.arctan2(w2*np.sign(w1), abs(w1)))
        tag = 'ξ→0, denetimde' if 0 <= psi < 30 else ('ξ→0 ama V_str→0' if -60 < psi < 0 else 'ok/denetim bozulur')
        p_(f"      kesir {fr:.0e}, işaret {'+' if sg > 0 else '−'}: ψ = {psi:+6.2f}°, dönüm: {r['turned']}  {tag}")

p_("    Analitik ölçüt: kinasyon/Kasner geçmişinde h = 1/3 ve w_S' = −t²V' (sürtünme yok) → t²V ∝ e^{(2 − c w_S)τ}.")
p_("      Tamlık ⇔ c·w_S > 2. Sert (stiff) bütçe Σp_i² + Σw² = 1 içinde w_S² ≤ 2/3 olduğundan:")
cc = r2*1.976
p_(f"      dilaton hızının sert bütçedeki payı > 6/c² = {6/cc**2:.3f}; yön sınırı ψ < arccos(√6/c) = {np.degrees(np.arccos(np.sqrt(6)/cc)):.1f}°")
p_("    Sayısal sınama (δφ̇/φ̇ = 1e-2 ile kinasyona çıkış; kayma ve T hızı kesri tarama):")
for Osig in (0.0, 1e-3, 3e-2, 0.1, 0.2):
    for fr in (0.0, 0.02, 0.05, 0.08):
        r = _bw(1.976, Osig, 0, fr, 200.0, dv=1e-2)
        p_(f"      Ω_σ={Osig:5.3f}, T-kesri={fr:4.2f}: {'tam (kinasyon)' if not r['turned'] else 'dönüm → EKSİK'}"
           f"  [kin {r['frac'][1]:.2f}, kayma {r['frac'][2]:.2f}]")
p_("    Açık evren: eğrilik ∝ a^-2 kinetiği (∝ a^-6) geçer, alan donar, V(φ_∞) < 0 sabit gibi davranır → dönüm.")
p_("    Bu, negatif potansiyelli yavaş büzülmede açık evren geçmişinin TAM OLMADIĞINI gösterir (KRS 2026 §8 açık-evren önermesine şerh).")

# ------------------------------------------------------------------ A5
p_("\nA5  Kinasyon geçmişi (a_E ∝ |t|^{1/3}, φ = √(2/3) L yönü ψ) üç çerçevede tamlık")
def frames_kin(psi):
    ps = np.radians(psi); q = r23
    ks = r2*np.cos(ps)*q; kt = r23*np.sin(ps)*q
    kV = ks; krho = kt - ks/3
    w11 = -0.5*(kV + krho); wst = w11 + 0.5*krho; p = 1/3
    return dict(E=p, w11=p+2*w11, st=p+2*wst, orb=krho + w11, obs=min(w11, wst))
allok = True
for psi in (0, 10, 20, 29, 45, 90, -30, -90, 180):
    d = frames_kin(psi); ok = min(d['E'], d['w11'], d['st'], d['orb']) >= -1 and d['obs'] >= -1
    allok &= ok if 0 <= psi < 30 else True
    p_(f"    ψ={psi:+4d}°: ışık E {d['E']:+.3f}, 11B {d['w11']:+.3f}, sicim {d['st']:+.3f}; orbifold {d['orb']:+.3f}; "
       f"gözlemci ω_min {d['obs']:+.3f} → {'tam' if ok else 'EKSİK'}")
# Kasner (kayma baskın, saf vakum) en kötü yön p_min = −1/3, ω = 0: Einstein çerçevesinde tam
p_(f"    Kasner (vakum) en kötü üs p_min = −1/3 ≥ −1 → tam. Denetimli kinasyon yönlerinde (0°–30°) tamlık: {allok}")

# ------------------------------------------------------------------ A6
p_("\nA6  Kuantum kararlılık")
p_("    Hiçlik kabarcığı (SS dairesi): B ≈ π² (R_E M_Pl)² / 2 ... ; R_E M_Pl = R_str (M_Pl/M_s) ∝ R_str s^{1/2} → B ∝ R_str² s")
for th, c in ((0, 2.795), (28, 2.468)):
    ks = r2*np.cos(np.radians(th))*(2/c)
    # beklenen kabarcık sayısı geçmiş ışık konisinde: N ~ ∫ dT T^3 exp(−B0 e^{ks ln T}) (yakınsak, ks>0)
    for B0 in (10, 50):
        T = np.logspace(0, 6, 4000)
        I = np.trapezoid(T**3*np.exp(-B0*T**ks), T)
        p_(f"      θ={th}°, k_s={ks:.3f}, B(t0)={B0}: ∫ T³ e^(−B) dT = {I:.2e} (sonlu; B(t0)↑ ile üstel söner)")
p_("    Mithani–Vilenkin sıfır boyuta tünelleme: yalnız kapalı (sonlu) uzayda tanımlı; kapalı durum A4'te zaten dışlandı.")
p_("    Sonsuz geçmişte H → 0, g_s → 0: ilmek ve anlıkhal düzeltmeleri e^(−s) ve s^−1 ile söner.")

open("acik48_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
print("\n".join(out))
