# Kapalı mı Açık mı, Zarlar Nasıl Buluşur? / Closed or Open, and How Do the Dice Meet?

Tolga Hakani (2026). Makale 51 / Paper 51.
*Closed or Open, and How Do the Dice Meet? Curvature, a Regular First Fire and the Edge Reading of the Creation Branch (H48).*
DOI: [10.5281/zenodo.25124711](https://doi.org/10.5281/zenodo.25124711)

Ana sonuçlar / main results:
- H45 içinde açık doğum yok (dört yol); varsayılmış uç branla (Varsayım K) açık dal; iki dalda N_b = −½ ln|Ω_K| + 5,85. /
  No open birth within H45 (four routes); an open branch with an assumed end-of-world brane (Assumption K); N_b = −½ ln|Ω_K| + 5.85 in both branches.
- Bran Casimir kuvveti (V ∝ −t⁻⁶) çarpışmayı düzgün kılar ama zamanında baskın olamaz: ln(L_kip/L) ≈ 0,81 ΔN_k + 5. /
  The brane Casimir force (V ∝ −t⁻⁶) makes the collision regular but cannot take over in time: ln(L_exit/L) ≈ 0.81 ΔN_k + 5.
- Genel aksiyon eğimi formülü ve kırmızı eğimli yaratılış çekicilerinde κ ≳ (2/3)(1 − n_s) ≈ 0,021. /
  General axion tilt formula and κ ≳ (2/3)(1 − n_s) ≈ 0.021 along red-tilted creation attractors.
- Kenar okuması (Varsayım D, E, C): CY kayması ≤ ×1,8; ΔN_k ≈ 35–58; f_NL ≈ +3…+6 (uç noktada). /
  Edge reading (Assumptions D, E, C): CY drift ≤ ×1.8; ΔN_k ≈ 35–58; f_NL ≈ +3…+6 (at the extremum).

## Dosyalar / Files

- `acik51.py` — açık doğum yolları, uç bran kapağı, genel sınır |γ| < √(3/2), eğrilik–kalıntı bağıntısı / open-birth routes, end-of-world cap, general bound, curvature–remnant relation (`yarat48_ekp.py` gerekir / needs) → `acik51_cikti.txt`
- `acikdal51.py` — Varsayım K açık dalı, ölçü karşılaştırması / Assumption K open branch, measure comparison → `acikdal51_cikti.txt`
- `ortak51.py` — Planck kalıntı profili + DESI ortak uyumu / joint Planck remnant profile + DESI fit (`mavi48_profil.json`) → `ortak51_cikti.txt`
- `duvar_koken.py` — duvar biçimleri ve koşu / forms of the wall and running → `duvar_koken_cikti.txt`
- `durma51.py` — bran Casimir terimiyle çarpışma / collision with the brane Casimir term → `durma51_cikti.txt`
- `bkt51.py` — bran kinetik terimleri ile Casimir enerjisi / Casimir energy with brane kinetic terms → `bkt51_cikti.txt`
- `zamanlama51.py` — zamanlama, hiyerarşi, e-kat bütçesi (logaritmik değişkenler) / timing, hierarchy, e-fold budget (log variables) → `zamanlama51_cikti.txt`
- `mekanizma51.py` — diklik, izleyen ve duvara yerelleşmiş terimler / steepness, tracking and wall-localized terms → `mekanizma51_cikti.txt`
- `zar51.py`, `aday51.py` — aday kaynaklar (membran anlıkhali, V₋ ile güçlenen terim, boyut çözümlemesi) / candidate sources → `zar51_cikti.txt`, `aday51_cikti.txt`
- `bag51.py` — genel eğim formülü, n_s = 0,9682 ailesi ve κ sınırı / general tilt formula, the n_s = 0.9682 family and the κ bound → `bag51_cikti.txt`
- `dnk51.py` — izotropi, CY kayması, ΔN_k bütçesi / isotropy, CY drift, ΔN_k budget → `dnk51_cikti.txt`
- `kuyruk51.py` — duvar sonrası mavi kuyruk, PBH ve kütleçekim dalgası / post-wall blue tail, PBHs and gravitational waves → `kuyruk51_cikti.txt`
- `donusum51.py` — kenar çekicisinde duvarda dönüşüm, f_NL ve pencere / conversion at the wall on the edge attractor, f_NL and window (`donusum48.py` gerekir / needs) → `donusum51_cikti.txt`
- `sekil51.py` — Şekil 1–2 (TR/EN); çıktı dosyalarını okur / Figures 1–2; reads the output files
- `yarat48_ekp.py`, `donusum48.py`, `mavi48_profil.json` — Makale 48'den / from Paper 48

Python 3.9+, numpy, scipy, matplotlib. Betikleri bu klasörden çalıştırın / run the scripts from this folder.
`mekanizma51.py` ve `donusum51.py` yaklaşık 30 saniye, ötekiler birkaç saniye sürer / take about 30 s; the others a few seconds.

## İlgili çalışmalar / Related

- Makale 48 / Paper 48: [10.5281/zenodo.25039499](https://doi.org/10.5281/zenodo.25039499) — yaratılış dalı (H48) / the creation branch (H48)
- Makale 50 / Paper 50: [10.5281/zenodo.25087290](https://doi.org/10.5281/zenodo.25087290) — kapalı–açık özdeşliği / closed–open identity

İletişim / contact: sedat_unal77@hotmail.com

Lisans / License: MIT
