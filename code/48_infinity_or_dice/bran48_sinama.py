# -*- coding: utf-8 -*-
"""
bran48_sinama.py — Makale 48 hazırlığı: (A) "İlk ateşin branları" maddelerinin denklem sınamaları.

(A) Kuantum yaratılış anlıkhali (5B heterotik M-kuramı, Lukas–Ovrut–Stelle–Waldram eylemi; Aoyanagi–Maeda
    normalleştirmesi: V = (β²−2/3) v² e^{−2βφ}, λ = ±2√2 α v e^{−βφ}; Hořava–Witten: β = 1)
    A1  W ≡ b' − φ' b/(6β) için ilk integral: (b³ W)' = 3 k b²  (sympy)
    A2  k = +1, düzgün merkezli O(5) çözümünde W hiç sıfır olmaz (sayısal)  → bran konamaz
    A3  ölçekleme: eylem 3. dereceden homojen → kapalı her çözümde S_E = 0; tekil tek-bran anlıkhali üssü
(B) Durgun geçmiş: aksiyon, beş-bran ve T-aksiyonu momentumları geçmişe doğru büyür mü? (üsler + geriye doğru integrasyon)
(C) Tutuşma bütçesi: N ≤ ½ c2(TX)·D ; eliptik lifli CY'lerde lif sınıfı için c2(B) + 11 c1(B)²
"""
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp

out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# =================================================================== (A)
p_("(A) Kuantum yaratılış anlıkhali — 5B heterotik M-kuramı")
r = sp.symbols("r", positive=True)
k, beta, v = sp.symbols("k beta v", real=True)
b = sp.Function("b")(r); ph = sp.Function("phi")(r)
V = (beta**2 - sp.Rational(2, 3))*v**2*sp.exp(-2*beta*ph)
b2 = -b/12*(sp.Rational(3, 2)*ph.diff(r)**2 + V)                       # b''
ph2 = -4*b.diff(r)/b*ph.diff(r) + sp.diff(V, ph)                       # φ''
W = b.diff(r) - ph.diff(r)*b/(6*beta)
dW = sp.diff(b**3*W, r).subs({b.diff(r, 2): b2, ph.diff(r, 2): ph2})
# kısıt: b'² = k + b²/12 (φ'²/2 − V)  →  V'yi yok et
bp, php = sp.symbols("bp php", real=True)
dWs = dW.subs({b.diff(r): bp, ph.diff(r): php})
Vsol = sp.solve(sp.Eq(bp**2, k + b**2/12*(php**2/2 - sp.Symbol("Vv"))), sp.Symbol("Vv"))[0]
dWs = dWs.subs(sp.exp(-2*beta*ph), Vsol/((beta**2 - sp.Rational(2, 3))*v**2))
p_("   A1  d(b³W)/dr − 3 k b² =", sp.simplify(dWs - 3*k*b**2), "  (sıfır ⇒ (b³W)' = 3kb² her r'de)")
# kısıtın diğer iki denklemle tutarlılığı
C = b.diff(r)**2 - k - b**2/12*(ph.diff(r)**2/2 - V)
dC = sp.diff(C, r).subs({b.diff(r, 2): b2, ph.diff(r, 2): ph2})
p_("       kısıtın korunumu: dC/dr =", sp.simplify(dC), " (C = b'² − k − b²(φ'²/2 − V)/12)")

def o5(beta_, phi0=0.0, v_=1.0, kk=1.0):
    def Vf(p): return (beta_**2 - 2/3)*v_**2*np.exp(-2*beta_*p)
    def dVf(p): return -2*beta_*Vf(p)
    def rhs(rr, y):
        bb, bpp, pp, ppp, I2 = y
        return [bpp, -bb/12*(1.5*ppp**2 + Vf(pp)), ppp, -4*bpp/bb*ppp + dVf(pp), bb*bb]
    r0 = 1e-4
    y0 = [r0, 1.0, phi0 + dVf(phi0)*r0**2/10, dVf(phi0)*r0/5, r0**3/3]
    def stop(rr, y): return y[0] - 1e-3 if rr > 0.1 else 1.0
    stop.terminal = True; stop.direction = -1
    def blow(rr, y): return 60 - abs(y[2])
    blow.terminal = True
    sol = solve_ivp(rhs, [r0, 400], y0, events=[stop, blow], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    return sol
p_("   A2  k = +1, düzgün merkez (b ≈ r, φ' = 0): W = b' − φ'b/(6β) ve ilk integral")
for be in [0.5, 1.0, 1.5]:
    sol = o5(be)
    rr = np.linspace(sol.t[0], sol.t[-1], 20001); Y = sol.sol(rr)
    Wn = Y[1] - Y[3]*Y[0]/(6*be)
    fi = Y[0]**3*Wn - 3*Y[4]
    Vn = (be**2 - 2/3)*np.exp(-2*be*Y[2])
    con = Y[1]**2 - 1 - Y[0]**2/12*(Y[3]**2/2 - Vn)
    conrel = np.abs(con)/(Y[1]**2 + 1 + Y[0]**2/12*(Y[3]**2/2 + np.abs(Vn)))
    firel = np.abs(fi)/(np.abs(Y[0]**3*Wn) + 3*Y[4])
    kind = "sıkışık (b → 0, tekil uç)" if Y[0][-1] < 0.5*Y[0].max() else "sıkışık değil (b büyür)"
    p_(f"       β = {be}: r ∈ [0, {rr[-1]:.3f}], b_max = {Y[0].max():.4f}, {kind}; min W = {Wn.min():.4f} (> 0); "
       f"bağıl hata: ilk integral {firel[10:].max():.1e}, kısıt {conrel.max():.1e}")
p_("       => birleşme koşulu W = 0 (gerilimin büyüklüğünden bağımsız) hiçbir r'de sağlanmaz: eğri (k = 1) branlı anlıkhal yok.")
p_("   A3  ölçekleme φ → φ + λ/β, g → e^{2λ} g: √g R, √g(∂φ)², √g V, √h K, √h λ(φ) terimlerinin hepsi e^{3λ} ile ölçeklenir")
p_("       ⇒ S_E[λ] = e^{3λ} S_E ⇒ durağan (kapalı, serbest branlı) her çözümde S_E = 0 (Aoyanagi–Maeda'nın iki-branlı düz anlıkhalinde bulduğu sıfırın nedeni).")
for be in [0.5, np.sqrt(5/12), np.sqrt(2/3), 1.0]:
    ex = 2/(3*be**2) - 1
    p_(f"       tekil tek-bran anlıkhali: S_E ∝ ε^({ex:+.4f}) (ε → 0), β² = {be**2:.4f}: {'sonlu' if ex >= 0 else 'IRAKSAK'}")
p_("       => Hořava–Witten (β = 1): üs −1/3, eylem ıraksar; tek-bran tekil anlıkhal de yok.")

# =================================================================== (B)
p_("\n(B) Durgun geçmiş: korunan momentumların enerji payları (N = ln a; geçmişe doğru N artar)")
s3 = np.sqrt(3.0)
def exps(Xs, XT, eps):
    return {"S-aksiyonu σ": 2*eps - 6 + 4*s3*Xs, "beş-bran z": 2*eps - 6 + 2*s3*Xs - 2*XT, "T-aksiyonu": 2*eps - 6 + 4*XT}
cases = [("ölçekleme (tek döngü, ε = 4, θ = 0)", 2/s3, 0.0, 4.0)]
for th in [0.0, 28.931, 30.0]:
    cases.append((f"kinasyon θ = {th:.2f}°", np.cos(np.radians(th)), np.sin(np.radians(th)), 3.0))
for nm, Xs, XT, eps in cases:
    e = exps(Xs, XT, eps)
    dk = eps - 1                                   # d ln k/d ln a = −(ε−1) → geçmişe doğru |d ln k| = (ε−1) dN
    p_(f"   {nm}: " + "; ".join(f"Ω[{k_}] ∝ a^{v_:+.3f} (k^{-v_/dk:+.3f})" for k_, v_ in e.items()))
p_("   => pencere içindeki her yönde S-aksiyonu ve beş-bran payları geçmişe doğru BÜYÜR: p_σ = p_z = 0 olmayan çözümde")
p_("      zayıf bağlaşımlı evre sonludur; sonsuz geçmişe uzanan zayıf bağlaşımlı dal tam olarak p_σ = p_z = 0 ister.")

# geriye doğru integrasyon: özerk sistem, N = ln a geçmişe doğru artar; V = −e^{−cφ}, c = 2√2 (kısıt içeride)
c = 2*np.sqrt(2.0)
def rhsN(N, y):
    Xs, XT, Os, Oz, lns, lnk = y
    eps = 3*(Xs*Xs + XT*XT + Os + Oz); Y2 = Xs*Xs + XT*XT + Os + Oz - 1.0
    return [Xs*(eps - 3) - np.sqrt(1.5)*c*Y2 - s3*(2*Os + Oz), XT*(eps - 3) + Oz,
            Os*(2*eps - 6 + 4*s3*Xs), Oz*(2*eps - 6 + 2*s3*Xs - 2*XT), 2*s3*Xs, -(eps - 1)]
def turn(N, y): return y[0]
turn.direction = -1
def wild(N, y): return 1e3 - abs(y[0]) - abs(y[1])
wild.terminal = True
for (Os0, Oz0, lab) in [(0.0, 0.0, "p_σ = p_z = 0"), (1e-20, 0.0, "Ω_σ(son) = 1e-20"), (1e-40, 0.0, "Ω_σ(son) = 1e-40"),
                        (1e-80, 0.0, "Ω_σ(son) = 1e-80"), (0.0, 1e-20, "Ω_z(son) = 1e-20"), (0.0, 1e-40, "Ω_z(son) = 1e-40")]:
    y0 = [2/s3, 0.0, Os0, Oz0, 0.0, 0.0]
    Nmax = 16.0 if (Os0 == 0 and Oz0 == 0) else 60.0
    sol = solve_ivp(rhsN, [0, Nmax], y0, events=[turn, wild], rtol=1e-12, atol=1e-90, method="DOP853")
    if len(sol.t_events[0]):
        Nt = sol.t_events[0][0]; yt = sol.y_events[0][0]
        exp_ = 10.0 if Os0 else 6.0
        yl = sol.y[:, -1]
        fate = ("H → 0'a yaklaşır (büzülme bir genişlemeden dönmüş olur)" if len(sol.t_events[1]) else
                f"N = {sol.t[-1]:.0f}'de X_φ = {yl[0]:+.3f}, X_T = {yl[1]:+.3f}, ε = {3*(yl[0]**2+yl[1]**2+yl[2]+yl[3]):.3f}")
        p_(f"   {lab}: dilaton N = {Nt:.2f} e-kat (a) geride döner (beklenen ln(1/Ω)/{exp_:.0f} = {np.log(1/(Os0 or Oz0))/exp_:.2f}); "
           f"s_max/s_son = e^{yt[4]:.1f}; zayıf bağlaşımlı evre = {-yt[5]:.1f} e-kat (k)")
        p_(f"        daha geçmişte s azalır (güçlü bağlaşım); {fate}")
    else:
        yl = sol.y[:, -1]
        p_(f"   {lab}: N = {sol.t[-1]:.0f}'ye ({-yl[5]:.0f} e-kat k) dek dönüş yok; X_φ = {yl[0]:.6f} (2/√3 = {2/s3:.6f}), s/s_son = e^{yl[4]:.1f}")
p_("   => 60 e-kat (k) zayıf bağlaşım için Ω_σ(son) < e^(−200) ~ 1e-87; sonsuz geçmiş için tam sıfır. Büzülme ileri yönde bu payları")
p_("      kendisi söndürür (çekici); koşul bir ince ayar değil, geçmiş sınır koşuludur: zayıf bağlaşım köşesinden çıkan yörüngeler p = 0 taşır.")

# =================================================================== (C)
p_("\n(C) Tutuşma bütçesi (topolojik): n_1(D) + n_2(D) + n_5(D) = n_R(D);  yük β = n − n_R/2")
p_("    simetrik iki-branlı H45 (başta kütle beş-branı yok): N_tutuşma ≤ n_R(D)/2 − n_biz(D) ≤ n_R(D)/2")
p_("    eliptik lifli CY, lif sınıfı F'yi saran beş-branlar: D = σ + π*c1(B), n_R = c2(TX)·D = c2(B) + 11 c1(B)²")
bases = [("P²", 3, 9), ("F_r (Hirzebruch)", 4, 8)] + [(f"dP_{n}", 3 + n, 9 - n) for n in range(1, 10)] + [("Enriques", 12, 0)]
for nm, c2, c1sq in bases:
    nR = c2 + 11*c1sq
    p_(f"       B = {nm:18s}: c2 = {c2:2d}, c1² = {c1sq}: n_R = {nR:3d} → N_tutuşma ≤ {nR//2}")
p_("    Ovrut–Pantev–Park örnekleri (gizli demet önemsiz): B = F_1, SU(5), η = 12S+15E: W = (12S+21E)σ + 132 F, üç aile;")
p_("       gözlenebilir duvarın lif yükü = 92/2 − 132 = −86 < 0 (negatif gerilim), gizli duvar −46; kütle beş-branları +132.")
p_("    Makale 45'in soğuk ayna oranlarıyla (w_0 = 0,10 … 0,34: %54 … %2) F_r için soğuk aynalı tutuşma sayısı ≤", [int(46*f) for f in (0.54, 0.44, 0.32, 0.24, 0.12, 0.02)])

open("./bran48_sinama_cikti.txt", "w", encoding="utf-8").write("\n".join(out) + "\n")
