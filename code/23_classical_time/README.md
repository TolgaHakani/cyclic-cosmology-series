# Klasik Zamanın Bittiği Yer / Where Classical Time Ends — kod / code

Tolga Hakani (2026). Planck donması–tepki hipotezi, zamansı ek boyutu ve Kaynak–Ayna–Zemin katmanları için bağımsız destek /
independent support for the Planck freezing–reaction hypothesis, its timelike extra dimension and the Source–Mirror–Ground layers.
DOI: [10.5281/zenodo.24662524](https://doi.org/10.5281/zenodo.24662524)

## Dosyalar / Files
- `ornek.py` — sabit w için uyarlamalı Metropolis–Hastings (Makale 20 olabilirliği) / adaptive MH for constant w. `python3 ornek.py 18000 1`
- `analiz.py` — P(w<−1), yırtılma süresi, e-katlama, hücre sayısı; klasik genişlemenin bittiği ölçekler (mod donması, ufuk entropisi, DKK, konformal anomali); küçük yırtılma → `analiz.json`
- `kuantum.py` — kuantum sınamaları (Bölüm 7): erken donma kabarcıkları, bugünkü bastırma, donmuş tensör gücü ve eğimi → `kuantum.json` / quantum tests.
- `sekil23.py` — Şekil 1 (sonsal, yırtılma süresi), Şekil 2 (ölçekler), Şekil 3 (kuantum sınamaları) / Figures 1–3.
- `zincir_1.npy`, `zincir_2.npy` — zincirler / chains (sütunlar / columns: h, ω_b, ω_c, w, χ²); `trip_*.npy` — fantom örneklerde (t_rip [Gyr], e-katlama, log10 hücre).

`ornek.py` serinin olabilirlik modüllerini kullanır / reuses: `veri_uyumu.py`, `sn_uyumu.py`, `buyume.py` (Makale 12), `notrino.py` (Makale 14).

Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib.

## İlgili çalışmalar / Related
Makale 1: 10.5281/zenodo.24534634 · Makale 20: 10.5281/zenodo.24659420 · Makale 21: 10.5281/zenodo.24660198

Lisans / License: MIT
