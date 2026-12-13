# -*- coding: utf-8 -*-
"""son56.py — tum56 parçalarını birleştirir ve özetler: düzeltilmiş geçen köşe sayıları, evre uzayı payı, f_NL ve g_NL dağılımı."""
import csv, glob, numpy as np, os
here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
R = [x for f in sorted(glob.glob(os.path.join(here, "tum56_parca*.csv"))) for x in csv.DictReader(open(f, encoding="utf-8"))]; out = []
def p_(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
fl = lambda x, k: float(x[k]); B = lambda x, k: x[k] == "True"
old = {(x["theta"], x["rho"], x["Aw"], x["beta"], x["r"]): x for x in csv.DictReader(open(os.path.join(here, "hacim54t_tablo.csv"), encoding="utf-8"))}
C = {}
for x in R: C.setdefault(int(x["ic"]), []).append(x)
p_(f"{len(C)} köşe, {len(R)} (köşe, evre) noktası")
# --- (1) alpha0 = pi/2'de düzeltilmiş sayım
q = 12; n_old = n_new = n_both = 0; lost = []; gained = []
for ic, xs in C.items():
    x = xs[q]; k = (x["theta"], x["rho"], x["Aw"], x["beta"], x["r"]); o = old[k]["ok_direct"] == "True"; nw = B(x, "direct"); n_old += o; n_new += nw; n_both += (o and nw)
    if o and not nw: lost.append((k, fl(x, "f"), fl(x, "Huv"), fl(x, "need"), fl(x, "rat")))
    if nw and not o: gained.append((k, fl(x, "f"), float(old[k]["fnl"])))
p_(f"(1) α0 = π/2'de doğrudan ölçütle geçen köşe: Makale 54 (iki harmonik) {n_old};  yerel türevle {n_new};  ikisinde de {n_both};  kaybedilen {len(lost)}, kazanılan {len(gained)}")
for k, f, hu, nd, rt in lost[:12]: p_(f"    kaybedilen {k}: f_NL={f:+.1f} H_UV={hu:.3f} M11={nd:.2e} hacim×{rt:.2f}")
for k, f, fo in gained[:12]: p_(f"    kazanılan {k}: yerel f_NL={f:+.1f} (iki harmonik {fo:+.1f})")
sub = lambda xs: xs[0]["theta"] == "28.9" and fl(xs[0], "r") <= 1
p_(f"    150 köşelik alt ızgarada (θ=28,9°, r ≤ 1): {sum(B(xs[q], 'direct') for xs in C.values() if sub(xs))} (Makale 54/55: 73)")
# --- (2) evre evre
any_b = sum(any(B(x, "base") for x in xs) for xs in C.values()); any_d = sum(any(B(x, "direct") for x in xs) for xs in C.values())
p_(f"(2) en az bir evrede geçen köşe: temel {any_b}, doğrudan {any_d} (300'de);  (köşe, evre) noktalarının geçen payı: temel {np.mean([B(x,'base') for x in R]):.3f}, doğrudan {np.mean([B(x,'direct') for x in R]):.3f}")
fr = np.array([np.mean([B(x, "direct") for x in xs]) for xs in C.values()]); p_(f"    geçen köşelerde geçen evre payı: ortanca {np.median(fr[fr>0]):.2f}, en çok {fr.max():.2f}")
for th in ("28.9", "28.7"):
    for rho in ("0.167", "0.2", "0.28"):
        for r in ("0.5", "1.0", "2.0"):
            s = [xs for xs in C.values() if xs[0]["theta"] == th and xs[0]["rho"] == rho and xs[0]["r"] == r]
            if s: p_(f"    θ={th} ρ={rho} r={r}: {len(s)} köşe; π/2'de geçen {sum(B(xs[q],'direct') for xs in s)}; en az bir evrede {sum(any(B(x,'direct') for x in xs) for xs in s)}; evre payı {np.mean([B(x,'direct') for xs in s for x in xs]):.3f}")
# --- (3) dağılımlar: geçen (köşe, evre) noktaları, düzgün evre; iki ağırlık: nokta başına eşit / köşe başına eşit
P = [x for x in R if B(x, "direct")]; F = np.array([fl(x, "f") for x in P]); G = np.array([fl(x, "g") for x in P]); cnt = {ic: sum(B(x, "direct") for x in xs) for ic, xs in C.items()}
W1 = np.full(len(P), 1/len(P)); W2 = np.array([1/cnt[int(x["ic"])] for x in P]); W2 /= W2.sum()
def wq(v, W, q_): i = np.argsort(v); return v[i][min(np.searchsorted(np.cumsum(W[i]), q_), len(v)-1)]
for nm, W in (("nokta başına eşit", W1), ("köşe başına eşit", W2)):
    p_(f"(3) f_NL, {nm}: ortanca {wq(F,W,.5):+.2f}; %68 {wq(F,W,.16):+.2f} … {wq(F,W,.84):+.2f}; %95 {wq(F,W,.025):+.2f} … {wq(F,W,.975):+.2f};  " + "; ".join(f"P(|f|<{c})={W[np.abs(F)<c].sum():.2f}" for c in (1, 2, 3, 5)) + f";  P(f<0)={W[F<0].sum():.2f}; P(f<-1)={W[F<-1].sum():.2f}; P(f>1)={W[F>1].sum():.2f}")
    p_(f"    g_NL: ortanca {wq(G,W,.5):+.0f}; %68 {wq(G,W,.16):+.0f} … {wq(G,W,.84):+.0f}; %95 {wq(G,W,.025):+.0f} … {wq(G,W,.975):+.0f};  τ_NL=(36/25)f²: ortanca {1.44*wq(F**2,W,.5):.1f}, %95 {1.44*wq(F**2,W,.95):.0f}")
a = np.array([fl(x, "alpha") for x in P])/np.pi; amp = np.array([abs(fl(x, "N1")) for x in P]); n1 = np.array([abs(float(old[(x['theta'], x['rho'], x['Aw'], x['beta'], x['r'])]['n1'])) for x in P])
p_(f"    geçen evreler: α0/π ∈ [{a.min():.2f}, {a.max():.2f}]; iki küme: (0,1) payı {np.mean(a<1):.2f};  genlik |N'|/n1: {np.min(amp/n1):.2f} … {np.max(amp/n1):.2f} (ortanca {np.median(amp/n1):.2f})")
for k, lab in (("Hd", "H_duvar"), ("Huv", "H_UV"), ("need", "M11 [GeV]"), ("Trh", "T_rh(4B) [GeV]"), ("Nd", "N_d"), ("rat", "hacim oranı")):
    v = np.array([fl(x, k) for x in P]); p_(f"    {lab}: {v.min():.3g} … {v.max():.3g} (ortanca {np.median(v):.3g})")
p_("    β'ya göre geçen noktalarda f_NL ortancası: " + "; ".join(f"β={b}: {np.median(F[[x['beta']==b for x in P]]):+.1f} ({sum(x['beta']==b for x in P)})" for b in ("0.01", "0.015", "0.02", "0.025", "0.03")))
with open(os.path.join(here, "tum56_tablo.csv"), "w", newline="", encoding="utf-8") as fh:
    wr = csv.DictWriter(fh, fieldnames=list(R[0].keys())); wr.writeheader(); wr.writerows(sorted(R, key=lambda x: (int(x["ic"]), int(x["j"]))))
open(os.path.join(here, "son56_cikti.txt"), "w", encoding="utf-8").write("\n".join(out) + "\n")
