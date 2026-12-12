# Kenarın Biçimi / The Shape of the Edge

Tolga Hakani (2026). Makale 54 / Paper 54.
*The Shape of the Edge: A One-Parameter Form of the Creation Attractor, the No-Scale Line and the Limits of the Condensate Source (H48).*
DOI: [10.5281/zenodo.25132205](https://doi.org/10.5281/zenodo.25132205)

Ana sonuçlar / main results:
- Kenar çekicisi V = −C e^{K/2} g₊² L^γ biçiminde yazılır; γ = 0,049 ≈ (3/2)(1 − n_s), θ = 28,91°. / The edge attractor has the form V = −C e^{K/2} g₊² L^γ; γ = 0.049 ≈ (3/2)(1 − n_s), θ = 28.91°.
- Tek terimli W için V = (ε − 3) e^K |W|²: kenar ölçeksiz (no-scale) çizgidir; F ve D terimi kaynakları dışlanır. / For a monomial W, V = (ε − 3) e^K |W|²: the edge is the no-scale line; F- and D-term sources are excluded.
- Eşit kesme ölçekleriyle yoğuşma kaynağı başarısızdır (360 köşeden 1); kesme ölçekleri (0,7–2,1)×10¹⁶ GeV. / With equal cutoffs the condensate source fails (1 of 360 corners); the cutoffs are (0.7–2.1)×10¹⁶ GeV.
- **Düzeltme / correction:** Makale 51–53'te CY kayması e^{|κ|N_d} alınmıştı; doğrusu e^{1,5|κ|N_d}. Hacim doğrudan izlenince Makale 53'ün 300 köşesinden 83'ü geçer (vekillerle 94 ve 58). / Papers 51–53 took the Calabi–Yau drift as e^{|κ|N_d}; the correct form is e^{1.5|κ|N_d}. With the volume tracked directly, 83 of the 300 corners of Paper 53 pass (94 and 58 with the proxies).

## Dosyalar / Files

- `kenar54.py` — kenar çekicisinin biçimi, sınanan üç biçim / form of the edge attractor, three forms tested → `kenar54_cikti.txt`
- `olceksiz54.py` — ölçeksiz özdeşliğin sembolik denetimi / symbolic check of the no-scale identity → `olceksiz54_cikti.txt`
- `kacis54.py` — eşit kesme ölçekleri, sabitlenen genlik oranı, 360 köşe / equal cutoffs, fixed amplitude ratio, 360 corners → `kacis54_cikti.txt`, `kacis54_tablo.csv` (~9 dk / min)
- `hacim54t.py` — Makale 53'ün 300 köşesi, CY hacmi doğrudan izlenerek / the 300 corners of Paper 53 with the volume tracked directly → `hacim54t_cikti.txt`, `hacim54t_tablo.csv` (~13 dk / min)
- `evre54.py` — sekiz köşede 48 aksiyon evresi / 48 axion phases in eight corners → `evre54_cikti.txt`
- `olcek54.py` — yoğuşma ölçekleri / condensation scales → `olcek54_cikti.txt` (`hacim54t_tablo.csv` gerekir / needs it)
- `sekil54.py` — Şekil 1 (TR/EN) / Figure 1 → `fig1_tr.png`, `fig1_en.png` (`hacim54t_tablo.csv` gerekir / needs it)
- `karma53.py`, `sinama53k.py` — Makale 53 (sürüm 2) paketinden, değişmeden / from the Paper 53 (version 2) package, unchanged

Python 3.9+, numpy, scipy, sympy, matplotlib. Betikleri bu klasörden çalıştırın / run from this folder.

`hacim54t_tablo.csv` sütunları / columns: Makale 53 tablosu + vmed (ortanca hacim değişimi / median volume change), vmax (bütün evreler / all phases), vmaxP (Planck 2σ evreleri / Planck 2σ phases), pvol, pfnl, pjoint, ok_v1, ok_v2, ok_direct, base.

## İlgili çalışmalar / Related

- Makale 53 / Paper 53 (v2): [10.5281/zenodo.25128560](https://doi.org/10.5281/zenodo.25128560) — yoğuşma kaynağı / the condensate source
- Makale 52 / Paper 52: [10.5281/zenodo.25125873](https://doi.org/10.5281/zenodo.25125873) — beş sınama / the five tests
- Makale 51 / Paper 51: [10.5281/zenodo.25124711](https://doi.org/10.5281/zenodo.25124711) — kenar okuması / the edge reading

İletişim / contact: sedat_unal77@hotmail.com

Lisans / License: MIT
