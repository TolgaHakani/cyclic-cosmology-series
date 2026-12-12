# -*- coding: utf-8 -*-
"""kacis54.py — Kaçış yönü kapatılınca (madde kütleli): ölçek eşlemesi Λ_L^{3C} = Λ^{b0} Π m^{2T}  =>  W = -C μ³ ξ e^{-8π² f/C},
ξ = Π (m/μ)^{2T/C} ≤ 1 (kütleler kesme ölçeğinde: ξ = 1).  Üs saf ayar kuramınınkidir: c = 8π²/C.
Bizim bran: G1 (C1), ayna bran: G2 (C2, saf):  ρ = C1/C2,  A_w = c1 x_+ = 2π/(C1 α_+),  x_+ = A_w C1/(8π²).
Genlik oranı artık serbest değil:  r = A2 e^{-ρ A_w}/A1 = (C2/C1) e^{-ρ A_w}/ξ.
Yoğuşma ölçeği: β ρ_duvar = 2 A1 A2 e^{-ρ A_w} G12 e^K,  e^K = x_+^{-4} (duvar), ρ_duvar = 3 H_duvar²:
  μ⁶ = 3 β H_duvar² x_+⁴ e^{ρ A_w} / (2 C1 C2 ξ (1 + 2ρ A_w)).   (K'nin toplamsal sabiti bilinmiyor: μ'de ~2 kat belirsizlik.)
Dönüşüm ve beş sınama: sinama53k (sürüm 2, kayma e^{1,5|κ|N_d})."""
import runpy, numpy as np, time, csv, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
S = runpy.run_path(os.path.join(here, "sinama53k.py"), run_name="lib"); conv, tests = S["conv"], S["tests"]
MP = 2.435e18; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)
G1 = [("SU(5)", 5), ("SO(10)", 8), ("E6", 12)]; G2 = [("E8", 30), ("E7", 18)]
if __name__ == "__main__":
    t0 = time.time(); rows = []
    p_("θ = 28,9°, L_kip = 10 ℓ11.  r = (C2/C1) e^{-ρ A_w}/ξ.")
    for g1, C1 in G1:
        for g2, C2 in G2:
            rho = C1/C2
            for xi in [1.0, 0.3]:
                for Aw in [2.0, 3.0, 4.0, 5.0, 6.0, 8.0]:
                    r = (C2/C1)*np.exp(-rho*Aw)/xi
                    for beta in [0.01, 0.015, 0.02, 0.025, 0.03]:
                        c = conv(28.9, Aw, beta, r, rho)
                        if c is None: continue
                        t = tests(28.9, Aw, c)
                        if t is None: continue
                        xp = Aw*C1/(8*np.pi**2)
                        mu = (3*beta*t["Hd"]**2*xp**4*np.exp(rho*Aw)/(2*C1*C2*xi*(1 + 2*rho*Aw)))**(1/6)
                        rows.append(dict(G1=g1, C1=C1, G2=g2, C2=C2, rho=round(rho, 4), xi=xi, Aw=Aw, beta=beta, r=r, alpha_p=2*np.pi/(C1*Aw), mu=mu, mu_GeV=mu*MP, **c, **t))
                s = [x for x in rows if x["G1"] == g1 and x["G2"] == g2 and x["xi"] == xi]; so = [x for x in s if x["ok"]]
                p_(f"{g1:6s} | {g2} | ρ={rho:.3f} ξ={xi}: {len(so):2d}/{len(s)} geçer" + (f";  A_w ∈ [{min(x['Aw'] for x in so):.0f}, {max(x['Aw'] for x in so):.0f}], r ∈ [{min(x['r'] for x in so):.2f}, {max(x['r'] for x in so):.2f}], α_+ ∈ [{min(x['alpha_p'] for x in so):.2f}, {max(x['alpha_p'] for x in so):.2f}], f_NL ∈ [{min(x['fnl'] for x in so):+.1f}, {max(x['fnl'] for x in so):+.1f}], μ ∈ [{min(x['mu_GeV'] for x in so):.1e}, {max(x['mu_GeV'] for x in so):.1e}] GeV" if so else "") + f"   [{time.time()-t0:.0f} s]")
    with open(os.path.join(here, "kacis54_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
    ok = [x for x in rows if x["ok"]]
    p_(f"Toplam {len(rows)} köşe; geçen {len(ok)}.")
    p_("Geçen köşeler (G1 G2 ξ A_w β | r α_+ | n1 f_NL pencere | H_UV M11 | μ(GeV) | kayma ort/en kötü):")
    for x in ok:
        p_(f"  {x['G1']:6s} {x['G2']} {x['xi']:.1f} {x['Aw']:.0f} {x['beta']:.3f} | {x['r']:.2f} {x['alpha_p']:.2f} | {x['n1']:+.4f} {x['fnl']:+.1f} %{100*x['win']:.0f} | {x['Huv']:.3f} {x['need']:.1e} | {x['mu_GeV']:.1e} | ×{x['drift']:.2f}/×{x['driftmax']:.2f}")
    mus = np.array([x["mu_GeV"] for x in rows]); p_(f"μ (bütün köşeler): {mus.min():.1e} – {mus.max():.1e} GeV; geçenlerde: " + (f"{min(x['mu_GeV'] for x in ok):.1e} – {max(x['mu_GeV'] for x in ok):.1e} GeV" if ok else "—"))
    open(os.path.join(here, "kacis54_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
