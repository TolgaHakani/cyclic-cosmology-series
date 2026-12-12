# -*- coding: utf-8 -*-
"""evre54.py — Varsayım D'nin etkin kuram içindeki yükü: duvardan çarpışmaya (L ~ ℓ11) CY hacminin gerçek değişimi, aksiyon evresine göre.
s = Re f_+ (hacim ölçüsü). Çarpışma: N_d k-e-kat = N_d/2 a-e-kat (kinasyon). Taban: β = 0 yörüngesindeki s (duvar geçişinin sonlu geometrik çarpanı bölünür).
Evre önceli düzgün (φ0 ∈ [0, 2π)).  f_NL(φ0) = (5/6) N''/N'^2, N(φ0) iki harmonikli Fourier uyumu (Makale 51–53 ile aynı)."""
import runpy, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
K = runpy.run_path(os.path.join(here, "karma53.py"), run_name="lib")
setup, traj, fG, S2, e_s, FAM = K["setup"], K["traj"], K["fG"], K["S2"], K["e_s"], K["FAM"]
FAM[28.912] = (1.51645, 1.45065)          # tek parametreli biçim V = -C e^{K/2} g_+² L^γ, γ = 0,04935 (kenar54.py)
out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
xs_of = lambda y: np.exp(y[0]/S2)*np.cosh(2*max(y[2], 0)/np.sqrt(6))**1.5
NP = 48; al = np.linspace(0, 2*np.pi, NP, endpoint=False)
if __name__ == "__main__":
    p_("Köşe | N_d | s/s_taban: ortanca [min, max] | P(hacim 2 kat içinde) | P(f_NL Planck 2σ) | P(ikisi birlikte) | P(hacim 1,5 kat içinde)")
    for (thd, rho, Aw, beta, r, Nd) in [(28.9, 1/6, 3.0, 0.02, 1.0, 3.67), (28.9, 1/6, 2.5, 0.015, 0.5, 3.67), (28.9, 0.2, 3.0, 0.02, 1.0, 3.67), (28.9, 0.28, 2.0, 0.02, 0.5, 3.67),
                                        (28.9, 1/6, 3.0, 0.03, 1.0, 3.67), (28.9, 1/6, 4.0, 0.01, 0.5, 3.67), (28.7, 1/6, 3.0, 0.02, 1.0, 3.91), (28.912, 1/6, 3.0, 0.02, 1.0, 3.66)]:
        Vbg, n, m, P0, Pw, rw = setup(thd, Aw); B = beta*rw*np.exp(2*S2*Pw)/abs(fG(Pw, 1e-14, rho)[2]); par = (B, r, rho, Aw); Na = Nd/2
        y0, _ = traj(Vbg, n, m, P0, None, 0.0, rho_stop=np.log(rw) + 6*Na); s0 = xs_of(y0)
        rat, Nv = [], []
        for a0 in al:
            yc, _ = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 6*Na); yf, _ = traj(Vbg, n, m, P0, par, a0, rho_stop=np.log(rw) + 24.0)
            rat.append(xs_of(yc)/s0 if yc is not None else np.nan); Nv.append(yf[8] if yf is not None else np.nan)
        rat = np.array(rat); Nv = np.array(Nv)
        ck = np.fft.rfft(Nv)/NP; n1 = 2*ck[1].real; n2 = 2*ck[2].real
        N1 = -n1*np.sin(al) - 2*n2*np.sin(2*al); N2 = -n1*np.cos(al) - 4*n2*np.cos(2*al)
        with np.errstate(divide="ignore"): f = (5/6)*N2/N1**2
        okv = np.abs(np.log(rat)) < np.log(2); okf = np.abs(f + 0.9) < 10.2; okv15 = np.abs(np.log(rat)) < np.log(1.5)
        p_(f"θ={thd} ρ={rho:.3f} A_w={Aw} β={beta} r={r} | {Nd} | {np.median(rat):.2f} [{rat.min():.2f}, {rat.max():.2f}] | {okv.mean():.2f} | {okf.mean():.2f} | {(okv & okf).mean():.2f} | {okv15.mean():.2f}   (n1={n1:+.4f}, f_NL(π/2)={(5/6)*4*n2/n1**2:+.1f})")
    open(os.path.join(here, "evre54_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
