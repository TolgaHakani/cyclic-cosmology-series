# Kütle Çekimi Başlangıçta Daha mı Güçlüydü? / Was Gravity Stronger at the Beginning? — kod / code

Tolga Hakani (2026). Ayna tarafı kütle çekiminin iki okumasının BBN, BAO, CMB ölçeği ve H0 ile sınanması /
testing two readings of mirror-side gravity with BBN, BAO, the CMB scale and H0.
DOI: [10.5281/zenodo.24662558](https://doi.org/10.5281/zenodo.24662558)

## Dosyalar / Files
- `gtest.py` — G(z) = G0[1 + δ f(z)] için profil olabilirlik; pencereler: yalnızca BBN ve erken (z > 300); BBN ω_b önceliği yerine Y_p + D/H → `gtest.json`; `python3 gtest.py ek` ω_c önceliksiz ve DES+SH0ES ek durumları → `gtest_ek.json`.
- `ozet24.py` — sınırlar, en iyi δ, H0; kuantum kütle çekimi gücü Q = (H t_P)^2 → `ozet24.json`.
- `sekil24.py` — Şekil 1 (δ profilleri), Şekil 2 (Q).

Modüller / modules: `veri_uyumu.py`, `sn_uyumu.py`, `notrino.py` (Makale 14).
Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib.

## İlgili çalışmalar / Related
Makale 1: 10.5281/zenodo.24534634 · Makale 16: 10.5281/zenodo.24638224 · Makale 20: 10.5281/zenodo.24659420 · Makale 21: 10.5281/zenodo.24660198 · Makale 22: 10.5281/zenodo.24660214 · Makale 23: 10.5281/zenodo.24662524

Lisans / License: MIT
