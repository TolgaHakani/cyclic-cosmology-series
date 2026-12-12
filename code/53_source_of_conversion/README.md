# Duvardaki Dönüşümün Kaynağı / The Source of the Conversion at the Wall

Tolga Hakani (2026). Makale 53 / Paper 53.
*The Source of the Conversion at the Wall: Gaugino Condensates on the Two Branes and the Edge Reading of the Creation Branch (H48).*
DOI: [10.5281/zenodo.25127601](https://doi.org/10.5281/zenodo.25127601)

**Sürüm 2 / Version 2** (12.12.2026, doi:[10.5281/zenodo.25128560](https://doi.org/10.5281/zenodo.25128560)): CY kayması e^{1,5|κ|N_d} olarak düzeltildi (sürüm 1'de e^{|κ|N_d}); `sinama53k.py` ve `sekil53.py` değişti, `karma53.py` aynı. Geçen köşe sayısı 94 → 58. / The Calabi–Yau drift is corrected to e^{1.5|κ|N_d} (it was e^{|κ|N_d} in version 1); `sinama53k.py` and `sekil53.py` changed, `karma53.py` is unchanged. Passing corners 94 → 58.

Ana sonuç / main result: Makale 48'in duvardaki dönüşüm terimi (Varsayım C), her branda birer gaugino yoğuşmasının süpergravite potansiyelinin çapraz terimidir; sabit bir W₀ kenar çekicisini bozar. 300 köşelik taramada 58 köşe Makale 52'nin beş sınamasını geçer (ρ = N₁/N₂ ≈ 1/6–0,28, A_w = 1,5–4, β = 0,01–0,03, r ≤ 1). /
The conversion term of Paper 48 at the wall (Assumption C) is the cross term of the supergravity potential of one gaugino condensate on each brane; a constant W₀ destroys the edge attractor. In a scan of 300 corners, 58 pass the five tests of Paper 52 (ρ = N₁/N₂ ≈ 1/6–0.28, A_w = 1.5–4, β = 0.01–0.03, r ≤ 1).

## Dosyalar / Files

- `karma53.py` — K = −3 ln(x₊^{4/3} − x₋^{4/3}), W = A₁e^{−c₁f₋} + A₂e^{−c₂f₊}: potansiyel (G₁₁, G₂₂, G₁₂), ters Kähler metriği, iki aksiyonlu δN; gizli terimin geçmişte sönmesi ve ilk tarama / potential, inverse Kähler metric, two-axion δN; decay of the mirror term and a first scan → `karma53_cikti.txt` (~30 s)
- `sinama53k.py` — 300 köşelik tarama ve Makale 52'nin beş sınaması / scan of 300 corners and the five tests of Paper 52 → `sinama53k_cikti.txt`, `sinama53k_tablo.csv` (~7 dk / min)
- `sekil53.py` — Şekil 1 (TR/EN) / Figure 1 → `fig1_tr.png`, `fig1_en.png`

Python 3.9+, numpy, scipy, sympy, pandas, matplotlib. Betikleri bu klasörden çalıştırın / run from this folder.

Tablo sütunları / table columns: theta, rho, Aw, beta, r; n1, n2, fnl (f_NL at φ₀ = π/2), win (Planck 2σ window), kmed, kmax (κ), rr (ρ_wall/ρ_0); Hd (H_wall), Hk (H at mode exit), Ra, need (required M₁₁, GeV), Huv, gw (Ω_GW), Trh (GeV), Nd, drift, driftmax, ok.

## İlgili çalışmalar / Related

- Makale 52 / Paper 52: [10.5281/zenodo.25125873](https://doi.org/10.5281/zenodo.25125873) — beş sınama / the five tests
- Makale 51 / Paper 51: [10.5281/zenodo.25124711](https://doi.org/10.5281/zenodo.25124711) — kenar okuması, Varsayım C / edge reading, Assumption C
- Makale 48 / Paper 48: [10.5281/zenodo.25039499](https://doi.org/10.5281/zenodo.25039499) — model terim / the model term

İletişim / contact: sedat_unal77@hotmail.com

Lisans / License: MIT
