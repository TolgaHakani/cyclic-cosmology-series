# Üstel Potansiyellerde Sınırsızlık Eyerlerinin Kapalı Biçimleri / Exact No-Boundary Saddle Points for Exponential Potentials

Tolga Hakani (2026). Makale 50 / Paper 50.
*Exact No-Boundary Saddle Points for Exponential Potentials: Inflation, Ekpyrosis and the ε → 1/ε Duality.*
DOI: [10.5281/zenodo.25087290](https://doi.org/10.5281/zenodo.25087290)

Ana sonuç / main result: üstel potansiyelde (V = ±e^{−cφ}, ε = c²/2) klasikleşen sınırsızlık eyerlerinin güney kutbu değeri
c φ^I_k = (2k+1) π ε / (1 − ε); enflasyon (ε < 1) ve ekpiroz (ε > 3) için aynı formül. /
For an exponential potential the pole value of the classical no-boundary saddles is c φ^I_k = (2k+1) π ε / (1 − ε), for inflation (ε < 1) and ekpyrosis (ε > 3) alike.

## Dosyalar / Files

- `enflasyon50.py` — ölçekleme simetrisini kullanmayan Newton kök bulma (φ^I ve dikey doğru X), geç zaman genliği a0 = α_açık, karmaşık tekil nokta τ_c = T_HT e^{iθ}, eyer kulesi (k = 1, 2), ε ↔ 1/ε ikiliği / Newton root finding without the scaling symmetry (φ^I and the vertical line X), late-time amplitude a0 = α_open, complex singular point τ_c = T_HT e^{iθ}, saddle tower (k = 1, 2), ε ↔ 1/ε duality → `enflasyon50_cikti.txt`
- `eylem50.py` — eyerin eyleminin gerçek kısmı (doğrudan), cos(πε/(1−ε)) çarpanının sınanması (ε = 1/3'te sıfır), Lehners (2015) karşılaştırması, karmaşık eylem özdeşliği / real part of the saddle action (direct), test of the cos(πε/(1−ε)) factor (zero at ε = 1/3), comparison with Lehners (2015), complex action identity → `eylem50_cikti.txt`
- `sekil50.py` — Şekil 1–2 (TR/EN) / Figures 1–2; çıktı dosyalarını okur / reads the output files
- `yarat48_ekp_cikti.txt` — Makale 48'in ekpirotik eyer ayarı (Şekil 1b için) / Paper 48's ekpyrotic saddle tuning (for Fig. 1b)

Python 3.9+, numpy, scipy, matplotlib. Betikleri bu klasörden çalıştırın / run the scripts from this folder.
`enflasyon50.py` yaklaşık 10 dakika, `eylem50.py` yaklaşık 10 saniye sürer / runs in about 10 minutes and 10 seconds.

## İlgili çalışmalar / Related

- Makale 48 / Paper 48: [10.5281/zenodo.25039499](https://doi.org/10.5281/zenodo.25039499) — ekpirotik dal için kapalı–açık özdeşliği / closed–open identity for the ekpyrotic branch

Lisans / License: MIT
