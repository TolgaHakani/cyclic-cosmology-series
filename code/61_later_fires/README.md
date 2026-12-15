# Sonraki Yangınlardan Ne Geçer / What Crosses the Later Fires

Tolga Hakani (2026). Makale 61 / Paper 61.
*What Crosses the Later Fires: Conditions for the Survival of the Primordial Signal through the Rekindlings, the Surviving Fraction, and a Timing Constraint on the Peel-Off (H45, H48).*
DOI: [10.5281/zenodo.25229569](https://doi.org/10.5281/zenodo.25229569)

Ana sonuçlar / main results:
- Yalnız adyabatik bir kip ve ortak yerel geçmişin belirlediği bir bırakım için eğrilik pertürbasyonu yeniden tutuşmalardan tam olarak geçer. / For a purely adiabatic mode and a deposit fixed by the common local history, the curvature perturbation crosses the rekindlings unchanged.
- Tek kaynak: T = 1 + L′/4, f_NL = f₀/T + 5L″/(24T²); L = ln X(z). Güç korunurken f_NL değişebilir (örnek: −2,7 → −4,35). / Single source: T = 1 + L′/4, f_NL = f₀/T + 5L″/(24T²); L = ln X(z). The power can be kept while f_NL changes (example: −2.7 → −4.35).
- Yeterli seyrelme (gerekli değil): R = 1 için X > 69,16 (Standart Model kopyası), X > 41,12 (tek foton). / Sufficient dilution (not necessary): for R = 1, X > 69.16 (Standard-Model copy), X > 41.12 (single photon).
- İzin verilen yanıt aralıkları kapalı biçimde; f₀ = −2,7 için ayrıca dar bir küçük-yanıt dalı (0,00215 < b < 0,00453), fiziksel geçerliliği gösterilmemiş. / Allowed response intervals in closed form; for f₀ = −2.7 also a narrow small-response branch (0.00215 < b < 0.00453), physical viability not established.
- Nedensel gürültü ~10⁻²² (20 MeV); e-kat bütçesi yaklaşık −ln X/4,05 kayar, iki köşe X = 10¹²'ye kadar geçer. / Causal noise ~10⁻²² (20 MeV); the e-fold budget shifts by about −ln X/4.05, both corners pass up to X = 10¹².
- Boşluk benzeri depo + sabit oranlı çekirdeklenme + süre vekili: geçiş başına X ≤ 1,36 / 1,99 / 3,31 (δ < 0,14 / 0,16 / 0,19); koşullu sayılar 4–14. H45'in öngörüsü değildir. / Vacuum-like reservoir + constant-rate nucleation + duration proxy: X ≤ 1.36 / 1.99 / 3.31 per transition (δ < 0.14 / 0.16 / 0.19); conditional counts 4–14. Not a prediction of H45.
- Açık / open: gerçek soğurma geçmişinin aksiyon evresine yanıtı (L′, L″). / the response of the actual absorption history to the axion phase (L′, L″).

## Dosyalar / Files

- `gecis61.py` — yeterli seyrelme, aktarım formülleri ve doğrusal olmayan denetim, nedensel gürültü (k* = aH), e-kat bütçesi / sufficient dilution, transfer formulas and nonlinear check, causal noise (k* = aH), e-fold budget → `gecis61_cikti.txt`
- `tekkaynak61.py` — T aksiyonunun eğimi, izin verilen yanıt aralıkları (kapalı biçim) / tilt of the T-axion, allowed response intervals (closed form) → `tekkaynak61_cikti.txt`
- `bozucu61b.py` — süzülme integrali, geçiş başına sınır ve sayılar / percolation integral, limits per transition and counts → `bozucu61b_cikti.txt`

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy. Her betik birkaç saniye sürer / each script takes a few seconds.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
