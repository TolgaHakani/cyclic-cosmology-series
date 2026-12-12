# H31 için Beş Boyutlu Belirleyici Sınama / A Five-Dimensional Decisive Test for H31 — kod / code

Tolga Hakani (2026). Israel bağlantı koşulları, Schwarzschild–AdS bulk ve dokunulmadan geçen ayna brane /
Israel junction conditions, a Schwarzschild–AdS bulk and the mirror brane that passes through.
DOI: [10.5281/zenodo.24665430](https://doi.org/10.5281/zenodo.24665430)

## Dosyalar / Files
- `bes_boyut.py` — 5B brane Friedmann denklemleri (±σ, ρ²/σ düzeltmesi, negatif branede ters işaret); düşük enerjide 4B kesin çözümün geri elde edilmesi, öz-tutarlılık μ = 2q/(q²+4), yön taraması (sabit g), bulk kütlesi M′ → `bes_boyut.json`.
- `bulk.py` — Schwarzschild-AdS5 bulk; çarpışmada göreli bulk rapiditesinin korunumu (esneklik g'yi belirler); KMA penceresi, yön taraması, ufuk koşulu, bulk yörüngeleri → `bulk.json`, `bulk_yorunge.json`.
- `bulk_esik.py` — KMA uyumlu çözüm için h_max ve boş ayna çözümünün kapalı biçimi → `bulk_esik.json`.
- `sekil33.py` — Şekil 1.

Gereksinimler / requirements: Python 3, numpy, scipy, matplotlib. (Çalışma süresi birkaç dakika / a few minutes.)

## İlgili çalışmalar / Related
Makale 31: 10.5281/zenodo.24664999 · Makale 32: 10.5281/zenodo.24665278

Lisans / License: MIT
