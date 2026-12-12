# Yeniden Tutuşan Evreni (H45) Sınamak / Testing the Rekindled Universe (H45) — kod / code

Tolga Hakani (2026). Makale 47 / Paper 47.
*Testing the Rekindled Universe (H45): the Primordial Spectrum, the Black-Hole Mass Budget, Sub-Solar Mirror Compact Objects and a Comb of Gravitational Waves*
DOI: [10.5281/zenodo.24972796](https://doi.org/10.5281/zenodo.24972796)

## Dosyalar / Files
- `tayf47.py` — Alan uzayı eğrilikleri (H45 bran modülleri K = −1/6; Kähler modülleri K = −2/n), n_s(b, c), gereken en küçük |b| = 2,475, dilaton penceresi θ ≤ 28,9°, Calabi–Yau hacmi ile orbifold uzunluğu eşlemesi / field-space curvatures, minimal |b|, dilaton window → `tayf47_cikti.txt`.
- `tayf47b.py` — (A) arka plan ve kiplerin yaklaşımsız sayısal çözümü (saat: φ), kayan diklik için n_s ve α_s; (B) tam heterotik Kähler potansiyelinde aksiyon bağlaşım eğimi b(ξ) ve b'nin sürüklenmesinden α_s / (A) exact numerical mode solution with φ as clock; (B) exact heterotic Kähler potential → `tayf47b_cikti.txt`, `tayf47b_veri.npz`.
- `soltan47.py` — Sołtan bütçesi: nüfus ortalamalı ayna terimi ⟨f⟩ için üst sınırlar ve en geç kapanma kırmızıya kayması; verim yozlaşması / Sołtan budget for the population-averaged mirror term → `soltan47_cikti.txt`, `soltan47_veri.npz`.
- `ayna_ko47.py` — Ayna kompakt cisimlerinin görünen kütleleri (w² ölçeklemesi), TOV + Love sayısı ile kompaktlık ve gelgit deformasyonunun değişmezliği, LVK O4a sınırının ölçeklenmesi ve ayna maddesinin karanlık madde payı X / apparent masses of mirror compact objects, invariance of compactness and tidal deformability, LVK bound → `ayna_ko47_cikti.txt`.
- `tarak47.py` — Yeniden tutuşmaların kütleçekim dalgası arka planı: genlik ve frekans, LISA / NANOGrav / ΔN_eff eşikleri, tarak örnekleri / gravitational-wave comb of the rekindlings → `tarak47_cikti.txt`, `tarak47_veri.npz`.
- `sekil47.py` — Şekil 1–3 (EN, TR): önce yukarıdaki betikleri çalıştırın, sonra `python sekil47.py CIKTI_KLASORU` / run the scripts above first, then `python sekil47.py OUTDIR`.

Gereksinimler / requirements: Python 3.9+, numpy, scipy, sympy, matplotlib. Betikleri bu klasörden çalıştırın / run the scripts from this folder.

## İlgili çalışmalar / Related
Makale 45: 10.5281/zenodo.24969486 · Makale 44: 10.5281/zenodo.24862832 · Makale 36: 10.5281/zenodo.24726308 · Makale 26: 10.5281/zenodo.24663055

Lisans / License: MIT
