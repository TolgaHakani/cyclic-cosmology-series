# Log-Periyodik Model Hâlâ Yaşıyor mu? / Is the Log-Periodic Model Still Alive? — kod / code

Tolga Hakani (2026). Hayaletsiz log-periyodik karanlık enerjinin genişleme, büyüme ve H0 verileriyle bütünsel değerlendirmesi /
a global assessment of ghost-free log-periodic dark energy against expansion, growth and H0 data.
DOI: [10.5281/zenodo.24659420](https://doi.org/10.5281/zenodo.24659420)

## Dosyalar / Files
- `bilanco.py` — 2 model × 2 SN örneği × 4 veri durumu için en küçük χ² / minimum χ² for 2 models × 2 SN samples × 4 data cases → `bilanco.json`.
- `bilanco_cpl.py` — karşılaştırma modelleri: hayaletsiz ve serbest CPL / comparison models: ghost-free and free CPL → `bilanco_cpl.json`, `ozet_cpl.json`.
- `ozet.py` — Δχ², ΔAIC, ΔBIC tablosu / table → `ozet.json`.
- `sekil20.py` — Şekil 1 / Figure 1 `fig1_{en,tr}.pdf`.

`bilanco.py` serinin önceki olabilirlik modüllerini kullanır / reuses the series' likelihood modules:
`veri_uyumu.py`, `sn_uyumu.py` (Makale 2 / Paper 2 ve Hızlanma), `buyume.py` (Makale 12), `notrino.py` (Makale 14).
Bunları aynı klasöre koyun / put them in the same folder.

Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib.

## İlgili çalışmalar / Related
Makale 2: 10.5281/zenodo.24534874 · Hızlanma: 10.5281/zenodo.24624838 · Makale 11: 10.5281/zenodo.24636622 · Makale 12: 10.5281/zenodo.24636914 · Makale 13: 10.5281/zenodo.24637069 · Makale 14: 10.5281/zenodo.24637555

Lisans / License: MIT
