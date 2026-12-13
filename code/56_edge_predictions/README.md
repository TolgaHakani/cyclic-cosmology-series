# Kenar Okuması Neyi Öngörür / What the Edge Reading Predicts

Tolga Hakani (2026). Makale 56 / Paper 56.
*What the Edge Reading Predicts: Local Non-Gaussianity Phase by Phase, a Closed but Flat Universe, and a Correction to Papers 53–55 (H48).*
DOI: [10.5281/zenodo.25154415](https://doi.org/10.5281/zenodo.25154415)

Ana sonuçlar / main results:
- **Düzeltme / correction:** Makale 53–55, yoğuşma modelinde f_NL'yi N(α₀)'ın iki Fourier harmoniğinden hesaplamıştı; β ≳ 0,02 için bu yanlıştır. Yerel türevle (5 noktalı sonlu fark) Makale 54'ün 83 köşesinde f_NL(π/2) = −6,8 … +7,6 (ortanca −1,4; önceki +2,3), 48 köşede işaret değişir. Makale 48/51/52'nin model terimi etkilenmez. / Papers 53–55 computed f_NL of the condensate model from two Fourier harmonics of N(α₀); this is wrong for β ≳ 0.02. With the local derivative (5-point finite difference) f_NL(π/2) = −6.8 … +7.6 in the 83 corners of Paper 54 (median −1.4; previously +2.3), with a sign change in 48. The model term of Papers 48/51/52 is not affected.
- Makale 54 ölçütüyle 300 köşeden 92'si geçer (önce 83); evre evre sınamada 150 köşe en az bir evrede, (köşe, evre) noktalarının %12'si geçer. / With the criterion of Paper 54, 92 of 300 corners pass (83 before); phase by phase, 150 corners pass in at least one phase and 12% of the (corner, phase) points pass.
- Öngörü / prediction: f_NL ortanca −2,7; %68: −7,4 … +2,6; P(f_NL < 0) = 0,71; g_NL ≈ −150; τ_NL = (6 f_NL/5)². / f_NL median −2.7; 68%: −7.4 … +2.6; P(f_NL < 0) = 0.71; g_NL ≈ −150; τ_NL = (6 f_NL/5)².
- Eğrilik / curvature: |Ω_K,0| ≈ 0,70 e^(−2 N_ön); eğim düzeltmesi 1/N_ön, koşma −1/N_ön². Evren kapalı doğar, ölçülebilir her duyarlıkta düzdür. / |Ω_K,0| ≈ 0.70 e^(−2 N_pre); tilt correction 1/N_pre, running −1/N_pre². The universe is born closed and is flat at any measurable precision.

## Dosyalar / Files

- `ince56.py` — dört köşede 720 evrede N(α₀) / N(α₀) at 720 phases in four corners (~3 dk / min) → `ince56_tablo.csv`, `ince56.npz`
- `kose52y.py` — Makale 52 köşelerinde yerel ve iki harmonikli f_NL / local and two-harmonic f_NL in the corners of Paper 52 → `kose52y_cikti.txt`
- `birebir56.py` — Makale 54'ün 83 köşesinde yerel ve iki harmonikli f_NL; Makale 54 ölçütüyle sayım / local vs two-harmonic f_NL in the 83 corners of Paper 54; count with the criterion of Paper 54 (girdi / input: `fnl56_N.csv`, `hacim54t_tablo.csv`, `tum56_tablo.csv`) → `birebir56_cikti.txt`
- `tum56.py` — 300 köşe × 48 evre taraması / scan of 300 corners × 48 phases (`python tum56.py 0 2` ve / and `python tum56.py 1 2`; her biri ~35 dk / min each) → `tum56_parca0.csv`, `tum56_parca1.csv`
- `son56.py` — taramanın özeti ve f_NL, g_NL dağılımları / summary of the scan and the distributions of f_NL, g_NL → `tum56_tablo.csv`, `son56_cikti.txt`. **Önce bunu çalıştırın / run this first:** `tum56_tablo.csv` (iki parçanın birleşimi; pakete boyut nedeniyle konmadı) `birebir56.py` ve `sekil56.py` için gereklidir / `tum56_tablo.csv` (the two parts merged; left out of the package for size) is needed by `birebir56.py` and `sekil56.py`
- `yeniden56.py` — Makale 55 çizelgelerinin yerel f_NL ile yeniden hesabı / the tables of Paper 55 recomputed with the local f_NL (`python yeniden56.py ns 0.9649`, `ns 0.9728`, `pre 1000`, `pre 300`, `pre 170`, `pre 100`; her biri ~12–15 dk / min each) → `yeniden56_cikti_*.txt`, `yeniden56_tablo_*.csv`
- `egrilik56.py` — yaratılış eyerinin eğriliği, eğim düzeltmesi ve koşma / curvature of the creation saddle, tilt correction and running → `egrilik56_cikti.txt`
- `sekil56.py` — Şekil 1 / Figure 1 → `fig1_tr.png`, `fig1_en.png`
- `fnl56_N.csv` — Makale 54'ün 83 köşesinde 48 evrede N(α₀) (`birebir56.py` girdisi; `tum56.py` ile aynı yörüngeler) / N(α₀) at 48 phases in the 83 corners of Paper 54 (input of `birebir56.py`; same trajectories as `tum56.py`)
- `karma53.py`, `sinama53k.py`, `hacim54t_tablo.csv` (Makale 53–54), `eyer55.py`, `karma55.py`, `sinama55k.py` (Makale 55), `donusum51.py`, `donusum48.py` (Makale 51/48): önceki paketlerden, değişmeden; kitaplık olarak kullanılır / unchanged from the earlier packages; used as libraries. `donusum51.py` içindeki eski mutlak yol `kose52y.py` tarafından yerel dosyayla değiştirilir / the old absolute path inside `donusum51.py` is redirected to the local file by `kose52y.py`.

Gereksinimler / requirements: Python 3.9+, NumPy, SciPy, SymPy, Matplotlib.

Not / note: `tum56.py` ve `yeniden56.py` çıktıları bu paketteki dosyalarla aynı betiklerden, çalışma klasöründe üretilmiştir; uzun koşular paket klasöründen yeniden çalıştırılmamıştır. / The outputs of `tum56.py` and `yeniden56.py` were produced by the same scripts in the working folder; the long runs were not repeated from the package folder.

Lisans / licence: kod MIT, makale CC BY 4.0. İletişim / contact: sedat_unal77@hotmail.com
