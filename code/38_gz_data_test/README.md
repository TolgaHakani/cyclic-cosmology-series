# Madde Güdümlü Radyonun Veriyle Sınanması: Nükleosentezden Bugüne G(z) / Testing the Matter-Driven Radion with Data: G(z) from Nucleosynthesis to Today — kod / code

Tolga Hakani (2026).
DOI: [10.5281/zenodo.24728701](https://doi.org/10.5281/zenodo.24728701)

## Dosyalar / Files
- `gz.py` — Makale 37'nin radyon denkleminden w(z), genişleme için G(z)/G0 = 1/(1−w²); Makale 24 olabilirliği (DESI DR2 BAO + θ* + SN [+ ω_c önceliği] [+ SH0ES]) ve ω_b BBN önceliği yerine Y_p + D/H; q ızgarasında (h, ω_b, ω_c) üzerinden en küçükleme. Kullanım / usage: `python3 gz.py <durum>` with durum ∈ {pp, pp_noomc, des, pp_shoes, pp_shoes_noomc} → `gz_<durum>.json`.
- `ozet38.py` — Δχ²(q) profilleri, en iyi q, %68/%95 aralıkları, H31 penceresiyle kesişim → `ozet38.json`, `ozet38_cikti.txt`.
- `sekil38.py` — Şekil 1 (dört panel) / Figure 1.

Modüller / modules: `veri_uyumu.py`, `sn_uyumu.py`, `notrino.py` (Makale 14, 20, 24) ve Pantheon+ / DES-SN5YR veri dosyaları; `gz.py` içindeki `LIK` yolunu bunların bulunduğu klasöre ayarlayın / set `LIK` in `gz.py` to their folder.
Gereksinimler / requirements: Python 3, numpy, scipy, pandas, matplotlib.

## İlgili çalışmalar / Related
Makale 14: 10.5281/zenodo.24637555 · Makale 20: 10.5281/zenodo.24659420 · Makale 24: 10.5281/zenodo.24662558 · Makale 34: 10.5281/zenodo.24725381 · Makale 37: 10.5281/zenodo.24726319

Lisans / License: MIT
