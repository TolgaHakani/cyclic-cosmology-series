# Yaratılışın Kenarı / The Edge of Creation

Tolga Hakani (2026). Makale 52 / Paper 52.
*The Edge of Creation: Five Tests of the Regular-Collision Reading of the Creation Branch (H48).*
DOI: [10.5281/zenodo.25125873](https://doi.org/10.5281/zenodo.25125873)

Ana sonuç / main result: Makale 51'in kenar okuması beş sınamadan (genlik, izotropi, izoeğrilik, 4B geçerlilik, enerji bütçesi) ve dönüşüm denetiminden iki köşede geçer: θ = 28,7° ve 28,9°, β = 0,03, L_kip = 10ℓ₁₁. Enerji bütçesi θ ≥ 28,7° ister (neredeyse dik yaklaşım). /
The edge reading of Paper 51 passes five tests (amplitude, isotropy, isocurvature, 4D validity, energy budget) and the conversion check at two corners: θ = 28.7° and 28.9°, β = 0.03, L_exit = 10ℓ₁₁. The energy budget requires θ ≥ 28.7° (an almost perpendicular approach).

## Dosyalar / Files

- `sinama52.py` — bütün sınamalar ve 12 köşelik tarama / all tests and the 12-corner scan → `sinama52_cikti.txt`
- `genlik52.py` — aksiyon genliği P_δϑ = (ε−1)²H²/(4π²Z), eğim denetimi, öz-tutarlı e-kat bütçesi / axion amplitude, tilt check, self-consistent e-fold budget → `genlik52_cikti.txt`
- `izoegrilik52.py` — kalan aksiyon izoeğriliği, aksiyonun karanlık madde payına sınır / residual axion isocurvature, bound on the axion share of dark matter → `izoegrilik52_cikti.txt`
- `olcek52.py` — duvarda 4B betimlemenin geçerliliği (gereken M₁₁) / validity of the 4D description at the wall (required M₁₁) → `olcek52_cikti.txt`
- `sekil52.py` — Şekil 1 (TR/EN) / Figure 1 (TR/EN)

Python 3.9+, numpy, scipy, matplotlib. Betikleri bu klasörden çalıştırın; her biri birkaç saniye sürer / run from this folder; each takes a few seconds.
Dönüşüm değerleri (n₁, f_NL, pencere, κ) Makale 51'in `donusum51` betiğinden alınmıştır / conversion values are taken from `donusum51` of Paper 51.

## İlgili çalışmalar / Related

- Makale 51 / Paper 51: [10.5281/zenodo.25124711](https://doi.org/10.5281/zenodo.25124711) — kenar okuması ve varsayımlar D, E, C / edge reading and Assumptions D, E, C
- Makale 48 / Paper 48: [10.5281/zenodo.25039499](https://doi.org/10.5281/zenodo.25039499) — yaratılış dalı (H48) / the creation branch (H48)

İletişim / contact: sedat_unal77@hotmail.com

Lisans / License: MIT
