# Sonsuzluk mu, yoksa zarların yaratılışı mı? / Infinity, or the creation of the dice?

Tolga Hakani (2026). Makale 48 / Paper 48.
*Infinity, or the creation of the dice? No-Boundary Creation of the Hořava–Witten Branes, a Wheeler–DeWitt Solution and the Red Tilt in the Rekindled Universe (H45).*
DOI: [10.5281/zenodo.25039499](https://doi.org/10.5281/zenodo.25039499)
Sürüm 2 / Version 2 — 12 Aralık / December 2026.

## Dosyalar / Files

Her betik aynı adlı `*_cikti.txt` dosyasını yazar / each script writes the `*_cikti.txt` file of the same name.

- `wdw48.py` — Wheeler–DeWitt tam çözümü, klasik sınıflar, yansıma e^{-2πν}, 0°–30° penceresi / exact Wheeler–DeWitt solution, classical classes, reflection, window → `wdw48_cikti.txt`
- `yarat48_ekp.py`, `yarat48_iki.py` — karmaşık sınırsızlık eyeri (Battarra–Lehners) / complex no-boundary saddle → `yarat48_*_cikti.txt`
- `olcu48.py` — kapalı–açık özdeşliği, dört kapalı biçim, ölçü / closed–open identity, four closed forms, measure → `olcu48_cikti.txt`
- `bes48.py` — beş boyutta baloncuk koşulu ve eyerin kaldırılması / 5D bubble condition and lift of the saddle → `bes48_cikti.txt`
- `kabarcik48.py` — dört boyutta yoktan baloncuk / 4D bubble of nothing → `kabarcik48_cikti.txt`
- `kapali48.py` — Ω_K(N), balon yarıçapı / curvature and balloon radius → `kapali48_cikti.txt`
- `egim48.py` — kuvvet yasası duvarı, sabit eğim / power-law wall, constant tilt → `egim48_cikti.txt`
- `sabitkuantum48.py` — sabit eğimin kuantum uyarlaması (genel c için WDW, eyer, iki alan) / quantum adaptation of constant tilt → `sabitkuantum48_cikti.txt`
- `kritik48.py` (zarf / envelope), `kritik48b.py` (kip düzeyi / mode level) — kritik yarıçap duvarı ve kayma / critical-radius wall and running → `kritik48*_cikti.txt`
- `yamulma48.py` — yamulma, yöne bağlı eğim, eşyönlülük sınırı / shear, direction-dependent tilt, isotropy bound → `yamulma48_cikti.txt`
- `durma48.py` — duvara varış açısı, çarpışma üssü κ / arrival angle at the wall, collision exponent → `durma48_cikti.txt`
- `donusum48.py` — duvarda aksiyon–eğrilik dönüşümü (δN), f_NL / axion–curvature conversion at the wall → `donusum48_cikti.txt`
- `yumusak48.py` — yumuşak duvar hipotezi (başarısız) / soft-wall hypothesis (fails) → `yumusak48_cikti.txt`
- `duvarates48.py` — duvar temasında iki bran (makaledeki kısa not; hipotez sınanmamıştır) / the two branes at the wall touch (short note in the paper; not a test) → `duvarates48_cikti.txt`
- `tayf48.py`, `planck48.py`, `planck48b.py` — kinasyon hafızası tayfı ve Planck 2018 sınaması / kination-memory spectrum and Planck 2018 test → `tayf48_cikti.txt`, `planck48*_cikti.txt`, `planck48_sonuc.json`
- `sekil48.py` — Şekil 1–2 (TR/EN) / Figures 1–2: `python sekil48.py CIKTI_KLASORU`
- **Sürüm 2 / Version 2:**
  - `kritik_yaricap48.py` — kritik yarıçap duvarının string kaynağı (Rohm; Atick–Witten): sarım kipinin bir döngü katkısı d^{D/2}, k_w = −D/2, eğim yok / string origin of the critical-radius wall: one-loop winding-mode term, no repulsion, no tilt → `kritik_yaricap48_cikti.txt`
  - `logduvar48.py` — iki döngü logaritmik duvarı: yarıçapı tutar ama n ≥ 2, kırmızı eğim yok / two-loop logarithmic wall: holds the radius but gives n ≥ 2 → `logduvar48_cikti.txt`
  - `gozlem48.py` — adayların kaymasının ACT DR6 ve Planck ile, eğriliğin DESI DR2 ile karşılaştırılması / running of the candidates vs ACT DR6 and Planck; curvature vs DESI DR2 → `gozlem48_cikti.txt`
  - `mavi48.py` (+ `planck48_cekirdek.py`, planck48.py düzeneği) — yaratılışın mavi kalıntısının Planck 2018 profil uyumu: N > 8,5 (%95) / Planck 2018 profile fit of the blue remnant of creation → `mavi48_cikti.txt`, `mavi48_profil.json`
  - `iki48b.py` — q = 175 iki alanlı eyer: büyüyen ağır bileşen c₋ = 0 sınır koşulu, kapalı eyerin klasikleşmesi / two-field saddle at q = 175 with the boundary condition c₋ = 0; classicalization → `iki48b_cikti.txt`
- Hazırlık betikleri / preparatory scripts: `acik48.py`, `cerceve48.py`, `potkaynak48.py`, `sabit48.py`, `gecis48.py`, `bran48_yorunge.py`, `bran48_sinama.py`

**Not / Note:** Bazı eski çıktılar sonradan düzeltilen ifadeler içerir: "Re S_E ≈ −180" yerine doğru değer −183,56/|V_SP|'dir; hazırlık çıktılarındaki genel "anlıkhal yok" ifadesi yalnız gerçek anlıkhaller içindir. Makaledeki değerler geçerlidir. / Some older outputs contain statements corrected later: the correct value is Re S_E = −183.56/|V_SP| (not ≈ −180); the general "no instanton" statement in preparatory outputs applies to real instantons only. The values in the paper are authoritative.

Python 3.9+, numpy, scipy, sympy, mpmath, matplotlib. Planck sınaması ayrıca camb ve cobaya ister; Planck 2018 olabilirlik verisi ayrıca indirilmelidir (`cobaya-install`, `COBAYA_PACKAGES_PATH`) / the Planck test also needs camb and cobaya, and the Planck 2018 likelihood data must be downloaded separately. Betikleri bu klasörden çalıştırın / run the scripts from this folder.

## İlgili çalışmalar / Related

- Makale 45 / Paper 45: [10.5281/zenodo.24969486](https://doi.org/10.5281/zenodo.24969486)
- Makale 47 / Paper 47: [10.5281/zenodo.24972796](https://doi.org/10.5281/zenodo.24972796)
- Makale 50 / Paper 50: [10.5281/zenodo.25087290](https://doi.org/10.5281/zenodo.25087290)

Lisans / License: MIT
