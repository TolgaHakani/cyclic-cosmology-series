# İki Branlı Bir Kozmolojide İlk Kara Delikleri Büyütmek / Growing the First Black Holes in a Two-Brane Cosmology — kod / code

Tolga Hakani (2026). Makale 44 / Paper 44. Sürüm 2 / version 2 (9 Aralık / December 2026).
DOI: [10.5281/zenodo.24862832](https://doi.org/10.5281/zenodo.24862832)

## Dosyalar / Files
- `gizli_buyume.py` — Paylaşılan ufuk muhasebesi: bükülmesi `a` olan bir sektör Eddington büyümesine `a^3 s` ekler; gereken büyüme çarpanı `k`, ayna (kararlı radyon, 2026 H31 penceresi) ve komşu çiftler (H41) / shared-horizon bookkeeping, required growth factor, mirror and neighbouring-pair limits → `gizli_buyume_cikti.txt`.
- `super_eddington.py` — Modelden bağımsız `<G> = <D(1-eps) mdot>` gereksinimi, görev döngüleri, aynanın tek başına gerekli yığılma hızı / required growth parameter, duty cycles, mirror-only requirement → `super_eddington_cikti.txt`.
- `pbh_tayf.py` — Gözlenen bollukta süper kütleli ilkel tohumlar için gereken P_R (Carr ve ark. 2021, Denk. 6) ve serinin tayfıyla karşılaştırma / curvature power needed for supermassive PBH seeds vs the series' spectrum → `pbh_tayf_cikti.txt`.
- `gz44.py` — Makale 38'in olabilirliği, Y_p = 0.2458 ± 0.0013 (LBT 2026) ile / Paper 38 likelihood with the new helium value → `gz44_<durum>.json`, `log44_<durum>.txt` (durum ∈ {pp_noomc, des}). Makale 38 arşivindeki `veri_uyumu.py`, `sn_uyumu.py`, `notrino.py` ve veri dosyalarını gerektirir; `LIK` yolunu ayarlayın / needs the Paper 38 archive modules; set `LIK`.
- `ozet44.py` — 2026 ΔN_eff < 0.107 ile H31 penceresi; hafif radyon dalının Δχ² profili / H31 window and light-radion Δχ² profile → `ozet44_cikti.txt`.
- `ortak_kd.py` — Makale 43'ten yaş fonksiyonu / age function from Paper 43.
- `sekil44.py` — Şekil 1 (EN, TR): `python sekil44.py OUTDIR`.
- `ayna_uv44.py` — Sürüm 2 / version 2: ayna pozitif gerilimli branda (Makale 45, a = 1/w): ayna katkısı f = s/w³ ve açığı kapatmak için gereken s / mirror on the positive-tension brane → `ayna_uv44_cikti.txt`.
- `soltan44.py` — Sürüm 2 / version 2: nüfus ortalamalı ışıksız ayna büyümesi ⟨f⟩ için Sołtan sınırı (Ueda vd. 2014 ışık bütçesi; yerel yoğunluk 4,8e5 ya da Liepold & Ma 2024 1,8e6) / Sołtan bound on the population-averaged dark mirror growth ⟨f⟩ → `soltan44_cikti.txt`.

Gereksinimler / requirements: Python 3.9+, numpy, scipy, matplotlib (gz44.py için ayrıca pandas / pandas for gz44.py).

## İlgili çalışmalar / Related
Makale 26: 10.5281/zenodo.24663055 · Makale 29: 10.5281/zenodo.24664043 · Makale 31: 10.5281/zenodo.24664999 · Makale 34: 10.5281/zenodo.24725381 · Makale 36: 10.5281/zenodo.24726308 · Makale 37: 10.5281/zenodo.24726319 · Makale 38: 10.5281/zenodo.24728701 · Makale 41: 10.5281/zenodo.24859980 · Makale 42: 10.5281/zenodo.24861057 · Makale 43: 10.5281/zenodo.24861773

Lisans / License: MIT
